#include "ObsidianGL/ObsidianGL.h"

#include <algorithm>
#include <atomic>
#include <mutex>
#include <thread>
#include <vector>

#include <glm/gtc/type_ptr.hpp>


#include "ObsidianGL/API/SIMDConfig.h"

#include "ObsidianGL/Buffers/FrameBuffer.h"

#include "ObsidianGL/Geometry/Clipper.h"
#include "ObsidianGL/Geometry/Triangle.h"

#include "ObsidianGL/Graphics/Color.h"
#include "ObsidianGL/Graphics/Texture.h"

#include "ObsidianGL/Defines/Defines.h"

#include "ObsidianGL/Managers/TextureManager.h"

#include "ObsidianGL/BufferObject.h"
#include "ObsidianGL/CommandBuffer.h"
#include "ObsidianGL/Shading/Math.h"
#include "ObsidianGL/Shading/Span.h"
#include "ObsidianGL/Shading/Sampler.h"
#include "ObsidianGL/Shading/Shader.h"
#include "ObsidianGL/RenderTarget.h"
#include "ObsidianGL/ResourcePool.h"
#include "ObsidianGL/PipelineVertex.h"
#include "ObsidianGL/Rasterization/RasterizationState.h"
#include "ObsidianGL/Rasterization/TriangleSetup.h"
#include "ObsidianGL/Rasterization/Tiling/TileRasterizer.h"

namespace
{
	struct RenderContext
	{
		ObsidianGL::Buffers::Framebuffer* BackBuffer = nullptr;
		ObsidianGL::Buffers::Framebuffer* FrontBuffer = nullptr;

		ObsidianGL::Buffers::ColorBuffer* CurrentColorBuffer = nullptr;
		ObsidianGL::Buffers::DepthBuffer* CurrentDepthBuffer = nullptr;

		uint8_t State = OGL_DEPTH_TEST | OGL_DEPTH_WRITE;
		uint16_t CullFace = OGL_BACK;
		uint16_t FrontFace = OGL_CCW;
		uint16_t PolygonModeFront = OGL_FILL;
		uint16_t PolygonModeBack = OGL_FILL;
		float PointSize = 1.0f;
		float LineWidth = 1.0f;
		uint16_t DepthFunc = OGL_LESS;

		uint16_t BlendSource = OGL_ONE;
		uint16_t BlendDestination = OGL_ZERO;

		bool ColorMaskR = true;
		bool ColorMaskG = true;
		bool ColorMaskB = true;
		bool ColorMaskA = true;

		uint16_t AlphaFunc = OGL_ALWAYS;
		float AlphaRef = 0.0f;

		int32_t ViewportX = 0;
		int32_t ViewportY = 0;
		uint32_t ViewportWidth = 0;
		uint32_t ViewportHeight = 0;

		uint32_t BoundTextureId = 0;
	};

	thread_local ObsidianGL::Rasterization::RasterizationState currentRasterizationState;
	thread_local uint32_t currentVaryingFloatCount = 0;

	thread_local RenderContext currentRenderContext;

	ObsidianGL::Buffers::ColorBuffer* frameRasterColorBuffer = nullptr;
	ObsidianGL::Buffers::DepthBuffer* frameRasterDepthBuffer = nullptr;
	int32_t frameRasterViewportX = 0;
	int32_t frameRasterViewportY = 0;
	uint32_t frameRasterViewportWidth = 0;
	uint32_t frameRasterViewportHeight = 0;
	float frameRasterPointSize = 1.0f;
	float frameRasterLineWidth = 1.0f;

	ObsidianGL::Managers::TextureManager textureManager;

	ObsidianGL::ResourcePool<ObsidianGL::BufferObject> bufferPool;
	ObsidianGL::ResourcePool<ObsidianGL::RenderTarget> renderTargetPool;

	constexpr uint32_t MAX_UNIFORM_BINDINGS = 8;
	uint32_t uniformBufferBindings[MAX_UNIFORM_BINDINGS] = {};

	constexpr uint32_t MAX_SHADER_STORAGE_BINDINGS = 8;
	uint32_t shaderStorageBufferBindings[MAX_SHADER_STORAGE_BINDINGS] = {};

	ObsidianGL::Rasterization::Tiling::TileRasterizer tileRasterizerInstance;

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	struct TileEntry
	{
		uint32_t Tile;
		ObsidianGL::Rasterization::Tiling::TileReference Reference;
	};

	struct WorkerBin
	{
		std::vector<TileEntry> TileEntries;
		uint64_t ResetGeneration = 0;
	};

	std::vector<ObsidianGL::Rasterization::Tiling::BinnedPrimitive> framePrimitives;
	std::vector<float> frameVaryingPool;
	std::atomic<uint32_t> framePrimitiveCount{ 0 };
	std::atomic<uint32_t> frameVaryingCount{ 0 };

	std::vector<WorkerBin*> workerBins;
	std::mutex workerBinsMutex;
	uint64_t frameGeneration = 1;
	uint32_t frameDrawIndex = 0;

	thread_local WorkerBin* currentBin = nullptr;
	thread_local uint32_t currentDrawIndex = 0;

	thread_local uint32_t currentPrimitiveCursor = 0;
	thread_local uint32_t currentPrimitiveLimit = 0;
	thread_local uint32_t currentVaryingCursor = 0;
	thread_local uint32_t currentVaryingLimit = 0;

	WorkerBin& AcquireThreadBin()
	{
		if (!currentBin)
		{
			WorkerBin* bin = new WorkerBin();

			std::lock_guard<std::mutex> lock(workerBinsMutex);
			workerBins.push_back(bin);
			currentBin = bin;
		}

		if (currentBin->ResetGeneration != frameGeneration)
		{
			currentBin->TileEntries.clear();
			currentBin->ResetGeneration = frameGeneration;
		}

		return *currentBin;
	}

	void ClaimFrameSlots(uint32_t p_maxPrimitives, uint32_t p_varyingFloatCount)
	{
		currentPrimitiveCursor = framePrimitiveCount.fetch_add(p_maxPrimitives, std::memory_order_relaxed);
		currentPrimitiveLimit = currentPrimitiveCursor + p_maxPrimitives;

		const uint32_t maxVaryings = p_maxPrimitives * 3 * p_varyingFloatCount;
		currentVaryingCursor = frameVaryingCount.fetch_add(maxVaryings, std::memory_order_relaxed);
		currentVaryingLimit = currentVaryingCursor + maxVaryings;
	}

	uint32_t AppendFrameVaryings(const float* const* p_sources, uint32_t p_vertexCount, uint32_t p_floatCount)
	{
		const uint32_t total = p_floatCount * p_vertexCount;

		if (currentVaryingCursor + total > currentVaryingLimit || static_cast<size_t>(currentVaryingCursor) + total > frameVaryingPool.size())
		{
			return UINT32_MAX;
		}

		const uint32_t offset = currentVaryingCursor;
		currentVaryingCursor += total;

		float* destination = frameVaryingPool.data() + offset;

		for (uint32_t v = 0; v < p_vertexCount; ++v)
		{
			std::copy(p_sources[v], p_sources[v] + p_floatCount, destination + static_cast<size_t>(v) * p_floatCount);
		}

		return offset;
	}

	uint32_t AppendFrameVaryingsScaled(const float* const* p_sources, const float* p_scales, uint32_t p_vertexCount, uint32_t p_floatCount)
	{
		const uint32_t total = p_floatCount * p_vertexCount;

		if (currentVaryingCursor + total > currentVaryingLimit || static_cast<size_t>(currentVaryingCursor) + total > frameVaryingPool.size())
		{
			return UINT32_MAX;
		}

		const uint32_t offset = currentVaryingCursor;
		currentVaryingCursor += total;

		float* destination = frameVaryingPool.data() + offset;

		for (uint32_t v = 0; v < p_vertexCount; ++v)
		{
			const float* source = p_sources[v];
			const float scale = p_scales[v];
			float* vertexDestination = destination + static_cast<size_t>(v) * p_floatCount;

			for (uint32_t k = 0; k < p_floatCount; ++k)
			{
				vertexDestination[k] = source[k] * scale;
			}
		}

		return offset;
	}

	void EmitBinnedPrimitive(const ObsidianGL::Rasterization::Tiling::BinnedPrimitive& p_primitive)
	{
		if (p_primitive.MaxX < p_primitive.MinX || p_primitive.MaxY < p_primitive.MinY)
		{
			return;
		}

		if (p_primitive.VaryingOffset == UINT32_MAX)
		{
			return;
		}

		if (currentPrimitiveCursor >= currentPrimitiveLimit || currentPrimitiveCursor >= framePrimitives.size())
		{
			return;
		}

		const uint32_t index = currentPrimitiveCursor++;
		framePrimitives[index] = p_primitive;

		const ObsidianGL::Rasterization::Tiling::TileReference reference{ currentDrawIndex, index };

		const uint32_t numTilesX = tileRasterizerInstance.NumTilesX;
		const uint32_t minTileX = static_cast<uint32_t>(p_primitive.MinX) / ObsidianGL::Rasterization::Tiling::TILE_SIZE;
		const uint32_t minTileY = static_cast<uint32_t>(p_primitive.MinY) / ObsidianGL::Rasterization::Tiling::TILE_SIZE;
		const uint32_t maxTileX = std::min(static_cast<uint32_t>(p_primitive.MaxX) / ObsidianGL::Rasterization::Tiling::TILE_SIZE, numTilesX - 1);
		const uint32_t maxTileY = std::min(static_cast<uint32_t>(p_primitive.MaxY) / ObsidianGL::Rasterization::Tiling::TILE_SIZE, tileRasterizerInstance.NumTilesY - 1);

		WorkerBin& bin = *currentBin;

		for (uint32_t tileY = minTileY; tileY <= maxTileY; ++tileY)
		{
			for (uint32_t tileX = minTileX; tileX <= maxTileX; ++tileX)
			{
				bin.TileEntries.push_back({ tileY * numTilesX + tileX, reference });
			}
		}
	}
#endif

	struct ColorMask
	{
		bool R;
		bool G;
		bool B;
		bool A;
	};

	inline float ComputeBlendFactor(uint16_t p_factor, float p_sourceComponent, float p_sourceAlpha, float p_destinationComponent, float p_destinationAlpha)
	{
		switch (p_factor)
		{
		case OGL_ZERO: return 0.0f;
		case OGL_ONE: return 1.0f;
		case OGL_SRC_COLOR: return p_sourceComponent;
		case OGL_ONE_MINUS_SRC_COLOR: return 1.0f - p_sourceComponent;
		case OGL_SRC_ALPHA: return p_sourceAlpha;
		case OGL_ONE_MINUS_SRC_ALPHA: return 1.0f - p_sourceAlpha;
		case OGL_DST_ALPHA: return p_destinationAlpha;
		case OGL_ONE_MINUS_DST_ALPHA: return 1.0f - p_destinationAlpha;
		case OGL_DST_COLOR: return p_destinationComponent;
		case OGL_ONE_MINUS_DST_COLOR: return 1.0f - p_destinationComponent;
		case OGL_SRC_ALPHA_SATURATE: return std::min(p_sourceAlpha, 1.0f - p_destinationAlpha);
		default: return 1.0f;
		}
	}

	inline uint32_t BlendAndMaskScalar(const glm::vec4& p_sourceColor, uint32_t p_destinationPacked, bool p_blendActive, uint16_t p_sourceFactor, uint16_t p_destinationFactor, const ColorMask& p_mask)
	{
		uint32_t result;

		if (p_blendActive)
		{
			float destinationR;
			float destinationG;
			float destinationB;
			float destinationA;

			ObsidianGL::Graphics::UnpackColorToFloat(p_destinationPacked, destinationR, destinationG, destinationB, destinationA);

			float sourceFactorR = ComputeBlendFactor(p_sourceFactor, p_sourceColor.r, p_sourceColor.a, destinationR, destinationA);
			float sourceFactorG = ComputeBlendFactor(p_sourceFactor, p_sourceColor.g, p_sourceColor.a, destinationG, destinationA);
			float sourceFactorB = ComputeBlendFactor(p_sourceFactor, p_sourceColor.b, p_sourceColor.a, destinationB, destinationA);
			float sourceFactorA = ComputeBlendFactor(p_sourceFactor, p_sourceColor.a, p_sourceColor.a, destinationA, destinationA);

			float destinationFactorR = ComputeBlendFactor(p_destinationFactor, p_sourceColor.r, p_sourceColor.a, destinationR, destinationA);
			float destinationFactorG = ComputeBlendFactor(p_destinationFactor, p_sourceColor.g, p_sourceColor.a, destinationG, destinationA);
			float destinationFactorB = ComputeBlendFactor(p_destinationFactor, p_sourceColor.b, p_sourceColor.a, destinationB, destinationA);
			float destinationFactorA = ComputeBlendFactor(p_destinationFactor, p_sourceColor.a, p_sourceColor.a, destinationA, destinationA);

			glm::vec4 blended;

			blended.r = std::min(1.0f, p_sourceColor.r * sourceFactorR + destinationR * destinationFactorR);
			blended.g = std::min(1.0f, p_sourceColor.g * sourceFactorG + destinationG * destinationFactorG);
			blended.b = std::min(1.0f, p_sourceColor.b * sourceFactorB + destinationB * destinationFactorB);
			blended.a = std::min(1.0f, p_sourceColor.a * sourceFactorA + destinationA * destinationFactorA);

			result = ObsidianGL::Graphics::PackColor(blended);
		}
		else
		{
			result = ObsidianGL::Graphics::PackColor(p_sourceColor);
		}

		if (!p_mask.R || !p_mask.G || !p_mask.B || !p_mask.A)
		{
			uint32_t writeMask = 0;

			if (p_mask.R) writeMask |= 0xFF000000;

			if (p_mask.G) writeMask |= 0x00FF0000;

			if (p_mask.B) writeMask |= 0x0000FF00;

			if (p_mask.A) writeMask |= 0x000000FF;

			result = (result & writeMask) | (p_destinationPacked & ~writeMask);
		}

		return result;
	}

	inline float NdcToScreenX(float p_ndcX)
	{
		return static_cast<float>(currentRenderContext.ViewportX) + (p_ndcX + 1.0f) * static_cast<float>(currentRenderContext.ViewportWidth) * 0.5f;
	}

	inline float NdcToScreenY(float p_ndcY)
	{
		return static_cast<float>(currentRenderContext.ViewportY) + (1.0f - p_ndcY) * static_cast<float>(currentRenderContext.ViewportHeight) * 0.5f;
	}

	inline bool AlphaTestPasses(float p_alpha, uint16_t p_alphaFunc, float p_alphaReference)
	{
		switch (p_alphaFunc)
		{
		case OGL_NEVER: return false;
		case OGL_LESS: return p_alpha < p_alphaReference;
		case OGL_EQUAL: return p_alpha == p_alphaReference;
		case OGL_LEQUAL: return p_alpha <= p_alphaReference;
		case OGL_GREATER: return p_alpha > p_alphaReference;
		case OGL_NOTEQUAL: return p_alpha != p_alphaReference;
		case OGL_GEQUAL: return p_alpha >= p_alphaReference;
		case OGL_ALWAYS: return true;
		default: return true;
		}
	}

	ObsidianGL::Geometry::BoundingBox2D FullFrameBounds()
	{
		return {
			0,
			0,
			static_cast<int32_t>(currentRenderContext.CurrentColorBuffer->Width - 1),
			static_cast<int32_t>(currentRenderContext.CurrentColorBuffer->Height - 1)
		};
	}

	inline bool DepthPassesScalar(float fragDepth, float storedDepth, uint16_t p_depthFunc)
	{
		switch (p_depthFunc)
		{
		case OGL_NEVER: return false;
		case OGL_LESS: return fragDepth < storedDepth;
		case OGL_EQUAL: return fragDepth == storedDepth;
		case OGL_LEQUAL: return fragDepth <= storedDepth;
		case OGL_GREATER: return fragDepth > storedDepth;
		case OGL_NOTEQUAL: return fragDepth != storedDepth;
		case OGL_GEQUAL: return fragDepth >= storedDepth;
		case OGL_ALWAYS: return true;
		default: return fragDepth < storedDepth;
		}
	}

#ifdef __AVX2__
	inline __m256 DepthPassesAVX2(const __m256& fragDepth, const __m256& storedDepth, uint16_t p_depthFunc)
	{
		switch (p_depthFunc)
		{
		case OGL_NEVER: return _mm256_setzero_ps();
		case OGL_LESS: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_LT_OQ);
		case OGL_EQUAL: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_EQ_OQ);
		case OGL_LEQUAL: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_LE_OQ);
		case OGL_GREATER: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_GT_OQ);
		case OGL_NOTEQUAL: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_NEQ_OQ);
		case OGL_GEQUAL: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_GE_OQ);
		case OGL_ALWAYS: return _mm256_cmp_ps(fragDepth, fragDepth, _CMP_EQ_OQ);
		default: return _mm256_cmp_ps(fragDepth, storedDepth, _CMP_LT_OQ);
		}
	}

	inline __m256 AlphaTestAVX2(const __m256& p_alpha, const __m256& p_alphaReference, uint16_t p_alphaFunc)
	{
		switch (p_alphaFunc)
		{
		case OGL_NEVER: return _mm256_setzero_ps();
		case OGL_LESS: return _mm256_cmp_ps(p_alpha, p_alphaReference, _CMP_LT_OQ);
		case OGL_EQUAL: return _mm256_cmp_ps(p_alpha, p_alphaReference, _CMP_EQ_OQ);
		case OGL_LEQUAL: return _mm256_cmp_ps(p_alpha, p_alphaReference, _CMP_LE_OQ);
		case OGL_GREATER: return _mm256_cmp_ps(p_alpha, p_alphaReference, _CMP_GT_OQ);
		case OGL_NOTEQUAL: return _mm256_cmp_ps(p_alpha, p_alphaReference, _CMP_NEQ_OQ);
		case OGL_GEQUAL: return _mm256_cmp_ps(p_alpha, p_alphaReference, _CMP_GE_OQ);
		case OGL_ALWAYS: return _mm256_cmp_ps(p_alpha, p_alpha, _CMP_EQ_OQ);
		default: return _mm256_cmp_ps(p_alpha, p_alpha, _CMP_EQ_OQ);
		}
	}

	inline __m256 BarycentricInterpolateAVX2(const __m256& p_weightW, const __m256& p_weightU, const __m256& p_weightV, const __m256& p_value0, const __m256& p_value1, const __m256& p_value2)
	{
		return _mm256_add_ps(_mm256_add_ps(_mm256_mul_ps(p_weightW, p_value0), _mm256_mul_ps(p_weightU, p_value1)), _mm256_mul_ps(p_weightV, p_value2));
	}

	inline __m256 InRangeMaskAVX2(const __m256& p_value, const __m256& p_minimum, const __m256& p_maximum)
	{
		return _mm256_and_ps(_mm256_cmp_ps(p_value, p_minimum, _CMP_GE_OQ), _mm256_cmp_ps(p_value, p_maximum, _CMP_LE_OQ));
	}

	inline __m256 NotDiscardedMaskAVX2(const __m256& p_outputAlpha)
	{
		return _mm256_cmp_ps(p_outputAlpha, _mm256_setzero_ps(), _CMP_GE_OQ);
	}

	inline __m256 SaturateAVX2(const __m256& p_value)
	{
		return _mm256_min_ps(_mm256_max_ps(p_value, _mm256_setzero_ps()), _mm256_set1_ps(1.0f));
	}

	inline void UnpackColorAVX2(const __m256i& p_packedColor, __m256& p_outRed, __m256& p_outGreen, __m256& p_outBlue, __m256& p_outAlpha)
	{
		const __m256 inverse255 = _mm256_set1_ps(1.0f / 255.0f);
		const __m256i byteMask = _mm256_set1_epi32(0xFF);

		p_outRed = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(p_packedColor, 24), byteMask)), inverse255);
		p_outGreen = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(p_packedColor, 16), byteMask)), inverse255);
		p_outBlue = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(p_packedColor, 8), byteMask)), inverse255);
		p_outAlpha = _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(p_packedColor, byteMask)), inverse255);
	}

	inline __m256i PackColorAVX2(const __m256& p_red, const __m256& p_green, const __m256& p_blue, const __m256& p_alpha)
	{
		const __m256 scale255 = _mm256_set1_ps(255.0f);

		__m256i packedColor = _mm256_slli_epi32(_mm256_cvtps_epi32(_mm256_mul_ps(p_red, scale255)), 24);
		packedColor = _mm256_or_si256(packedColor, _mm256_slli_epi32(_mm256_cvtps_epi32(_mm256_mul_ps(p_green, scale255)), 16));
		packedColor = _mm256_or_si256(packedColor, _mm256_slli_epi32(_mm256_cvtps_epi32(_mm256_mul_ps(p_blue, scale255)), 8));
		packedColor = _mm256_or_si256(packedColor, _mm256_cvtps_epi32(_mm256_mul_ps(p_alpha, scale255)));

		return packedColor;
	}

	inline void BlendSourceAlphaAVX2(__m256& p_red, __m256& p_green, __m256& p_blue, __m256& p_alpha, const RGBA8* p_destination)
	{
		const __m256i destinationPacked = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p_destination));

		__m256 destinationRed;
		__m256 destinationGreen;
		__m256 destinationBlue;
		__m256 destinationAlpha;

		UnpackColorAVX2(destinationPacked, destinationRed, destinationGreen, destinationBlue, destinationAlpha);

		const __m256 ones = _mm256_set1_ps(1.0f);
		const __m256 oneMinusSourceAlpha = _mm256_sub_ps(ones, p_alpha);

		p_red = _mm256_min_ps(ones, _mm256_add_ps(_mm256_mul_ps(p_red, p_alpha), _mm256_mul_ps(destinationRed, oneMinusSourceAlpha)));
		p_green = _mm256_min_ps(ones, _mm256_add_ps(_mm256_mul_ps(p_green, p_alpha), _mm256_mul_ps(destinationGreen, oneMinusSourceAlpha)));
		p_blue = _mm256_min_ps(ones, _mm256_add_ps(_mm256_mul_ps(p_blue, p_alpha), _mm256_mul_ps(destinationBlue, oneMinusSourceAlpha)));
		p_alpha = _mm256_min_ps(ones, _mm256_add_ps(_mm256_mul_ps(p_alpha, p_alpha), _mm256_mul_ps(destinationAlpha, oneMinusSourceAlpha)));
	}

	inline void StoreColorMaskedAVX2(RGBA8* p_destination, const __m256i& p_packedColor, const __m256& p_insideMask, int p_insideBits)
	{
		if (p_insideBits == 0xFF)
		{
			_mm256_storeu_si256(reinterpret_cast<__m256i*>(p_destination), p_packedColor);

			return;
		}

		const __m256 oldColors = _mm256_castsi256_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(p_destination)));
		const __m256 blended = _mm256_blendv_ps(oldColors, _mm256_castsi256_ps(p_packedColor), p_insideMask);

		_mm256_storeu_si256(reinterpret_cast<__m256i*>(p_destination), _mm256_castps_si256(blended));
	}

	inline void StoreDepthMaskedAVX2(Depth* p_destination, const __m256& p_depth, const __m256& p_insideMask, int p_insideBits)
	{
		if (p_insideBits == 0xFF)
		{
			_mm256_storeu_ps(p_destination, p_depth);

			return;
		}

		const __m256 oldDepth = _mm256_loadu_ps(p_destination);
		const __m256 newDepth = _mm256_blendv_ps(oldDepth, p_depth, p_insideMask);

		_mm256_storeu_ps(p_destination, newDepth);
	}
#endif

#if defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
	inline __m128 DepthPassesSSE(const __m128& fragDepth, const __m128& storedDepth, uint16_t p_depthFunc)
	{
		switch (p_depthFunc)
		{
		case OGL_NEVER: return _mm_setzero_ps();
		case OGL_LESS: return _mm_cmplt_ps(fragDepth, storedDepth);
		case OGL_EQUAL: return _mm_cmpeq_ps(fragDepth, storedDepth);
		case OGL_LEQUAL: return _mm_cmple_ps(fragDepth, storedDepth);
		case OGL_GREATER: return _mm_cmpgt_ps(fragDepth, storedDepth);
		case OGL_NOTEQUAL: return _mm_cmpneq_ps(fragDepth, storedDepth);
		case OGL_GEQUAL: return _mm_cmpge_ps(fragDepth, storedDepth);
		case OGL_ALWAYS: return _mm_cmpeq_ps(fragDepth, fragDepth);
		default: return _mm_cmplt_ps(fragDepth, storedDepth);
		}
	}

	inline __m128 AlphaTestSSE(const __m128& p_alpha, const __m128& p_alphaReference, uint16_t p_alphaFunc)
	{
		switch (p_alphaFunc)
		{
		case OGL_NEVER: return _mm_setzero_ps();
		case OGL_LESS: return _mm_cmplt_ps(p_alpha, p_alphaReference);
		case OGL_EQUAL: return _mm_cmpeq_ps(p_alpha, p_alphaReference);
		case OGL_LEQUAL: return _mm_cmple_ps(p_alpha, p_alphaReference);
		case OGL_GREATER: return _mm_cmpgt_ps(p_alpha, p_alphaReference);
		case OGL_NOTEQUAL: return _mm_cmpneq_ps(p_alpha, p_alphaReference);
		case OGL_GEQUAL: return _mm_cmpge_ps(p_alpha, p_alphaReference);
		case OGL_ALWAYS: return _mm_cmpeq_ps(p_alpha, p_alpha);
		default: return _mm_cmpeq_ps(p_alpha, p_alpha);
		}
	}

	inline __m128 BarycentricInterpolateSSE(const __m128& p_weightW, const __m128& p_weightU, const __m128& p_weightV, const __m128& p_value0, const __m128& p_value1, const __m128& p_value2)
	{
		return _mm_add_ps(_mm_add_ps(_mm_mul_ps(p_weightW, p_value0), _mm_mul_ps(p_weightU, p_value1)), _mm_mul_ps(p_weightV, p_value2));
	}

	inline __m128 InRangeMaskSSE(const __m128& p_value, const __m128& p_minimum, const __m128& p_maximum)
	{
		return _mm_and_ps(_mm_cmpge_ps(p_value, p_minimum), _mm_cmple_ps(p_value, p_maximum));
	}

	inline __m128 NotDiscardedMaskSSE(const __m128& p_outputAlpha)
	{
		return _mm_cmpge_ps(p_outputAlpha, _mm_setzero_ps());
	}

	inline __m128 SaturateSSE(const __m128& p_value)
	{
		return _mm_min_ps(_mm_max_ps(p_value, _mm_setzero_ps()), _mm_set1_ps(1.0f));
	}

	inline __m128 SelectSSE(const __m128& p_mask, const __m128& p_newValue, const __m128& p_oldValue)
	{
#ifdef OBSIDIAN_USE_SSE41
		return _mm_blendv_ps(p_oldValue, p_newValue, p_mask);
#else
		return _mm_or_ps(_mm_and_ps(p_mask, p_newValue), _mm_andnot_ps(p_mask, p_oldValue));
#endif
	}

	inline void UnpackColorSSE(const __m128i& p_packedColor, __m128& p_outRed, __m128& p_outGreen, __m128& p_outBlue, __m128& p_outAlpha)
	{
		const __m128 inverse255 = _mm_set1_ps(1.0f / 255.0f);
		const __m128i byteMask = _mm_set1_epi32(0xFF);

		p_outRed = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(p_packedColor, 24), byteMask)), inverse255);
		p_outGreen = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(p_packedColor, 16), byteMask)), inverse255);
		p_outBlue = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(p_packedColor, 8), byteMask)), inverse255);
		p_outAlpha = _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(p_packedColor, byteMask)), inverse255);
	}

	inline __m128i PackColorSSE(const __m128& p_red, const __m128& p_green, const __m128& p_blue, const __m128& p_alpha)
	{
		const __m128 scale255 = _mm_set1_ps(255.0f);

		__m128i packedColor = _mm_slli_epi32(_mm_cvtps_epi32(_mm_mul_ps(p_red, scale255)), 24);
		packedColor = _mm_or_si128(packedColor, _mm_slli_epi32(_mm_cvtps_epi32(_mm_mul_ps(p_green, scale255)), 16));
		packedColor = _mm_or_si128(packedColor, _mm_slli_epi32(_mm_cvtps_epi32(_mm_mul_ps(p_blue, scale255)), 8));
		packedColor = _mm_or_si128(packedColor, _mm_cvtps_epi32(_mm_mul_ps(p_alpha, scale255)));

		return packedColor;
	}

	inline void BlendSourceAlphaSSE(__m128& p_red, __m128& p_green, __m128& p_blue, __m128& p_alpha, const RGBA8* p_destination)
	{
		const __m128i destinationPacked = _mm_loadu_si128(reinterpret_cast<const __m128i*>(p_destination));

		__m128 destinationRed;
		__m128 destinationGreen;
		__m128 destinationBlue;
		__m128 destinationAlpha;

		UnpackColorSSE(destinationPacked, destinationRed, destinationGreen, destinationBlue, destinationAlpha);

		const __m128 ones = _mm_set1_ps(1.0f);
		const __m128 oneMinusSourceAlpha = _mm_sub_ps(ones, p_alpha);

		p_red = _mm_min_ps(ones, _mm_add_ps(_mm_mul_ps(p_red, p_alpha), _mm_mul_ps(destinationRed, oneMinusSourceAlpha)));
		p_green = _mm_min_ps(ones, _mm_add_ps(_mm_mul_ps(p_green, p_alpha), _mm_mul_ps(destinationGreen, oneMinusSourceAlpha)));
		p_blue = _mm_min_ps(ones, _mm_add_ps(_mm_mul_ps(p_blue, p_alpha), _mm_mul_ps(destinationBlue, oneMinusSourceAlpha)));
		p_alpha = _mm_min_ps(ones, _mm_add_ps(_mm_mul_ps(p_alpha, p_alpha), _mm_mul_ps(destinationAlpha, oneMinusSourceAlpha)));
	}

	inline void StoreColorMaskedSSE(RGBA8* p_destination, const __m128i& p_packedColor, const __m128& p_insideMask, int p_insideBits)
	{
		if (p_insideBits == 0xF)
		{
			_mm_storeu_si128(reinterpret_cast<__m128i*>(p_destination), p_packedColor);

			return;
		}

		const __m128 oldColors = _mm_castsi128_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(p_destination)));
		const __m128 blended = SelectSSE(p_insideMask, _mm_castsi128_ps(p_packedColor), oldColors);

		_mm_storeu_si128(reinterpret_cast<__m128i*>(p_destination), _mm_castps_si128(blended));
	}

	inline void StoreDepthMaskedSSE(Depth* p_destination, const __m128& p_depth, const __m128& p_insideMask, int p_insideBits)
	{
		if (p_insideBits == 0xF)
		{
			_mm_storeu_ps(p_destination, p_depth);

			return;
		}

		const __m128 oldDepth = _mm_loadu_ps(p_destination);
		const __m128 newDepth = SelectSSE(p_insideMask, p_depth, oldDepth);

		_mm_storeu_ps(p_destination, newDepth);
	}
#endif

	bool SetupTriangle(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const ObsidianGL::Rasterization::RasterizationState& p_state, ObsidianGL::Rasterization::TriangleSetup& p_outTriangleSetup, bool& p_outSwapWinding)
	{
		if (p_clipPosition0.w <= 0.0f || p_clipPosition1.w <= 0.0f || p_clipPosition2.w <= 0.0f)
		{
			return false;
		}

		const float invW0 = 1.0f / p_clipPosition0.w;
		float invW1 = 1.0f / p_clipPosition1.w;
		float invW2 = 1.0f / p_clipPosition2.w;

		const glm::vec3 ndc0 = glm::vec3(p_clipPosition0) * invW0;
		glm::vec3 ndc1 = glm::vec3(p_clipPosition1) * invW1;
		glm::vec3 ndc2 = glm::vec3(p_clipPosition2) * invW2;

		const glm::vec2 screen0(NdcToScreenX(ndc0.x), NdcToScreenY(ndc0.y));
		glm::vec2 screen1(NdcToScreenX(ndc1.x), NdcToScreenY(ndc1.y));
		glm::vec2 screen2(NdcToScreenX(ndc2.x), NdcToScreenY(ndc2.y));

		const float area = (screen1.x - screen0.x) * (screen2.y - screen0.y) - (screen1.y - screen0.y) * (screen2.x - screen0.x);

		if (std::abs(area) < 0.5f)
		{
			return false;
		}

		if (p_state.CullEnabled)
		{
			const bool isFrontFacing = (p_state.FrontFace == OGL_CCW) ? (area < 0.0f) : (area > 0.0f);

			if ((p_state.CullFace == OGL_BACK && !isFrontFacing) || (p_state.CullFace == OGL_FRONT && isFrontFacing))
			{
				return false;
			}
		}

		const bool swapWinding = (area < 0.0f);

		if (swapWinding)
		{
			std::swap(screen1, screen2);
			std::swap(ndc1, ndc2);
			std::swap(invW1, invW2);
		}

		p_outTriangleSetup.Triangle = ObsidianGL::Geometry::Triangle(screen0, screen1, screen2);

		if (p_outTriangleSetup.Triangle.InvFixedDoubledArea == 0.0f)
		{
			return false;
		}

		p_outTriangleSetup.InvW0 = invW0;
		p_outTriangleSetup.InvW1 = invW1;
		p_outTriangleSetup.InvW2 = invW2;
		p_outTriangleSetup.Depth0 = ndc0.z * 0.5f + 0.5f;
		p_outTriangleSetup.Depth1 = ndc1.z * 0.5f + 0.5f;
		p_outTriangleSetup.Depth2 = ndc2.z * 0.5f + 0.5f;

		p_outSwapWinding = swapWinding;

		return true;
	}

	void RasterizeTriangle3D_Scalar(const ObsidianGL::Rasterization::TriangleSetup& p_triangleSetup, const float* p_varying0OverW, const float* p_varying1OverW, const float* p_varying2OverW, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const ObsidianGL::Shading::Shader* shader = p_state.Shader;

		if (!shader || !shader->FragmentScalar)
		{
			return;
		}

		const int32_t minX = std::max(p_triangleSetup.Triangle.BoundingBox.MinX, p_clipBounds.MinX);
		const int32_t minY = std::max(p_triangleSetup.Triangle.BoundingBox.MinY, p_clipBounds.MinY);
		const int32_t maxX = std::min(p_triangleSetup.Triangle.BoundingBox.MaxX, p_clipBounds.MaxX);
		const int32_t maxY = std::min(p_triangleSetup.Triangle.BoundingBox.MaxY, p_clipBounds.MaxY);

		if (maxX < minX || maxY < minY)
		{
			return;
		}

		const float invW0 = p_triangleSetup.InvW0;
		const float invW1 = p_triangleSetup.InvW1;
		const float invW2 = p_triangleSetup.InvW2;
		const float depth0 = p_triangleSetup.Depth0;
		const float depth1 = p_triangleSetup.Depth1;
		const float depth2 = p_triangleSetup.Depth2;

		const bool depthTest = p_state.DepthTest && currentRenderContext.CurrentDepthBuffer;
		const bool depthWrite = p_state.DepthWrite && currentRenderContext.CurrentDepthBuffer;
		const uint16_t depthFunc = p_state.DepthFunc;
		const bool blendActive = p_state.BlendEnabled;
		const uint16_t blendSource = p_state.BlendSource;
		const uint16_t blendDestination = p_state.BlendDestination;
		const ColorMask colorMask{ .R = p_state.ColorMaskR, .G = p_state.ColorMaskG, .B = p_state.ColorMaskB, .A = p_state.ColorMaskA };
		const bool alphaTestActive = p_state.AlphaTestEnabled;
		const uint16_t alphaFunc = p_state.AlphaFunc;
		const float alphaReference = p_state.AlphaRef;
		const bool needsPerPixelWrite = blendActive || !colorMask.R || !colorMask.G || !colorMask.B || !colorMask.A;

		const void* uniforms = p_state.Uniforms;
		const void* ubo = p_state.UBO;
		const void* ssbo = p_state.SSBO;
		const uint32_t ssboCount = p_state.SSBOCount;
		const uint32_t varyingCount = shader->VaryingFloatCount;

		float interpolated[OGL_MAX_VARYING_FLOATS];

		for (int32_t y = minY; y <= maxY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			for (int32_t x = minX; x <= maxX; ++x)
			{
				float w;
				float u;
				float v;

				// TODO: this recomputes the edge functions from scratch for every pixel, the SIMD paths step them incrementally, this scalar one should too
				if (!p_triangleSetup.Triangle.ComputeBarycentricCoordinates(x, y, w, u, v))
				{
					continue;
				}

				const float oneOverW = w * invW0 + u * invW1 + v * invW2;
				const float correctedW = 1.0f / oneOverW;
				const float depth = w * depth0 + u * depth1 + v * depth2;

				if (depth < 0.0f || depth > 1.0f)
				{
					continue;
				}

				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x], depthFunc))
				{
					continue;
				}

				for (uint32_t k = 0; k < varyingCount; ++k)
				{
					interpolated[k] = (w * p_varying0OverW[k] + u * p_varying1OverW[k] + v * p_varying2OverW[k]) * correctedW;
				}

				float rgba[4];

				shader->FragmentScalar(interpolated, uniforms, ubo, ssbo, ssboCount, rgba);

				if (rgba[3] < 0.0f)
				{
					continue;
				}

				glm::vec4 color(rgba[0], rgba[1], rgba[2], rgba[3]);

				if (alphaTestActive && !AlphaTestPasses(color.a, alphaFunc, alphaReference))
				{
					continue;
				}

				if (needsPerPixelWrite)
				{
					colorRow[x] = BlendAndMaskScalar(color, colorRow[x], blendActive, blendSource, blendDestination, colorMask);
				}
				else
				{
					colorRow[x] = ObsidianGL::Graphics::PackColor(color);
				}

				if (depthWrite && depthRow)
				{
					depthRow[x] = depth;
				}
			}
		}
	}

#ifdef OBSIDIAN_USE_AVX2
	void RasterizeTriangle3D_AVX2(const ObsidianGL::Rasterization::TriangleSetup& p_triangleSetup, const float* p_varying0OverW, const float* p_varying1OverW, const float* p_varying2OverW, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const ObsidianGL::Shading::Shader* shader = p_state.Shader;
		const ObsidianGL::Geometry::Triangle& triangle = p_triangleSetup.Triangle;

		const int32_t minX = std::max(triangle.BoundingBox.MinX, p_clipBounds.MinX);
		const int32_t minY = std::max(triangle.BoundingBox.MinY, p_clipBounds.MinY);
		const int32_t maxX = std::min(triangle.BoundingBox.MaxX, p_clipBounds.MaxX);
		const int32_t maxY = std::min(triangle.BoundingBox.MaxY, p_clipBounds.MaxY);

		if (maxX < minX || maxY < minY)
		{
			return;
		}

		const float invW0 = p_triangleSetup.InvW0;
		const float invW1 = p_triangleSetup.InvW1;
		const float invW2 = p_triangleSetup.InvW2;
		const float depth0 = p_triangleSetup.Depth0;
		const float depth1 = p_triangleSetup.Depth1;
		const float depth2 = p_triangleSetup.Depth2;

		const float* varying0OverW = p_varying0OverW;
		const float* varying1OverW = p_varying1OverW;
		const float* varying2OverW = p_varying2OverW;

		const bool depthTest = p_state.DepthTest && currentRenderContext.CurrentDepthBuffer;
		const bool depthWrite = p_state.DepthWrite && currentRenderContext.CurrentDepthBuffer;
		const uint16_t depthFunc = p_state.DepthFunc;
		const bool blendActive = p_state.BlendEnabled;
		const uint16_t blendSource = p_state.BlendSource;
		const uint16_t blendDestination = p_state.BlendDestination;
		const ColorMask colorMask{ .R = p_state.ColorMaskR, .G = p_state.ColorMaskG, .B = p_state.ColorMaskB, .A = p_state.ColorMaskA };
		const bool colorMaskAllOn = colorMask.R && colorMask.G && colorMask.B && colorMask.A;
		const bool alphaTestActive = p_state.AlphaTestEnabled;
		const uint16_t alphaFunc = p_state.AlphaFunc;
		const float alphaReference = p_state.AlphaRef;
		const bool simdBlend = blendActive && blendSource == OGL_SRC_ALPHA && blendDestination == OGL_ONE_MINUS_SRC_ALPHA;
		const bool needsPerPixelWrite = (blendActive && !simdBlend) || !colorMaskAllOn;

		const void* uniforms = p_state.Uniforms;
		const void* ubo = p_state.UBO;
		const void* ssbo = p_state.SSBO;
		const uint32_t ssboCount = p_state.SSBOCount;
		const uint32_t varyingCount = shader->VaryingFloatCount;

		const __m256 inverseW0 = _mm256_set1_ps(invW0);
		const __m256 inverseW1 = _mm256_set1_ps(invW1);
		const __m256 inverseW2 = _mm256_set1_ps(invW2);
		const __m256 depthVertex0 = _mm256_set1_ps(depth0);
		const __m256 depthVertex1 = _mm256_set1_ps(depth1);
		const __m256 depthVertex2 = _mm256_set1_ps(depth2);
		const __m256 zeros = _mm256_setzero_ps();
		const __m256 ones = _mm256_set1_ps(1.0f);
		const __m256 alphaReferenceVector = _mm256_set1_ps(alphaReference);

		const auto baryConst = triangle.PrepareSIMDBarycentricSetup8();

		alignas(32) ObsidianGL::Shading::Float8 interpolatedSimd[OGL_MAX_VARYING_FLOATS];
		alignas(32) ObsidianGL::Shading::Float8 outRGBA[4];

		float interpolatedScalar[OGL_MAX_VARYING_FLOATS];

		for (int32_t y = minY; y <= maxY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			int32_t x = minX;

			for (; x + 7 <= maxX; x += 8)
			{
				__m256 weightU;
				__m256 weightV;
				__m256 weightW;
				__m256 insideMask;

				triangle.ComputeBarycentricCoordinates8(baryConst, x, y, weightW, weightU, weightV, insideMask);

				int insideBits = _mm256_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m256 interpolatedDepth = BarycentricInterpolateAVX2(weightW, weightU, weightV, depthVertex0, depthVertex1, depthVertex2);

				insideMask = _mm256_and_ps(insideMask, InRangeMaskAVX2(interpolatedDepth, zeros, ones));

				if (depthTest && depthRow)
				{
					__m256 bufferedDepth = _mm256_loadu_ps(&depthRow[x]);
					insideMask = _mm256_and_ps(insideMask, DepthPassesAVX2(interpolatedDepth, bufferedDepth, depthFunc));
				}

				insideBits = _mm256_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m256 oneOverW = BarycentricInterpolateAVX2(weightW, weightU, weightV, inverseW0, inverseW1, inverseW2);
				__m256 perspectiveW = _mm256_div_ps(ones, oneOverW);

				for (uint32_t k = 0; k < varyingCount; ++k)
				{
					__m256 accumulated = BarycentricInterpolateAVX2(weightW, weightU, weightV, _mm256_set1_ps(varying0OverW[k]), _mm256_set1_ps(varying1OverW[k]), _mm256_set1_ps(varying2OverW[k]));

					interpolatedSimd[k].Value = _mm256_mul_ps(accumulated, perspectiveW);
				}

				shader->FragmentSimd(interpolatedSimd, uniforms, ubo, ssbo, ssboCount, outRGBA);

				insideMask = _mm256_and_ps(insideMask, NotDiscardedMaskAVX2(outRGBA[3].Value));
				insideBits = _mm256_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m256 red = SaturateAVX2(outRGBA[0].Value);
				__m256 green = SaturateAVX2(outRGBA[1].Value);
				__m256 blue = SaturateAVX2(outRGBA[2].Value);
				__m256 alpha = SaturateAVX2(outRGBA[3].Value);

				if (alphaTestActive)
				{
					insideMask = _mm256_and_ps(insideMask, AlphaTestAVX2(alpha, alphaReferenceVector, alphaFunc));
					insideBits = _mm256_movemask_ps(insideMask);

					if (insideBits == 0)
					{
						continue;
					}
				}

				if (needsPerPixelWrite)
				{
					alignas(32) float sourceR[8];
					alignas(32) float sourceG[8];
					alignas(32) float sourceB[8];
					alignas(32) float sourceA[8];
					alignas(32) float depths[8];

					_mm256_store_ps(sourceR, red);
					_mm256_store_ps(sourceG, green);
					_mm256_store_ps(sourceB, blue);
					_mm256_store_ps(sourceA, alpha);
					_mm256_store_ps(depths, interpolatedDepth);

					for (int i = 0; i < 8; ++i)
					{
						if (insideBits & (1 << i))
						{
							glm::vec4 source(sourceR[i], sourceG[i], sourceB[i], sourceA[i]);

							colorRow[x + i] = BlendAndMaskScalar(source, colorRow[x + i], blendActive, blendSource, blendDestination, colorMask);

							if (depthWrite && depthRow)
							{
								depthRow[x + i] = depths[i];
							}
						}
					}
				}
				else
				{
					if (simdBlend)
					{
						BlendSourceAlphaAVX2(red, green, blue, alpha, &colorRow[x]);
					}

					const __m256i packedColor = PackColorAVX2(red, green, blue, alpha);

					StoreColorMaskedAVX2(&colorRow[x], packedColor, insideMask, insideBits);

					if (depthWrite && depthRow)
					{
						StoreDepthMaskedAVX2(&depthRow[x], interpolatedDepth, insideMask, insideBits);
					}
				}
			}

			for (; x <= maxX; ++x)
			{
				float w;
				float u;
				float v;

				if (!triangle.ComputeBarycentricCoordinates(x, y, w, u, v))
				{
					continue;
				}

				const float oneOverW = w * invW0 + u * invW1 + v * invW2;
				const float correctedW = 1.0f / oneOverW;
				const float depth = w * depth0 + u * depth1 + v * depth2;

				if (depth < 0.0f || depth > 1.0f)
				{
					continue;
				}

				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x], depthFunc))
				{
					continue;
				}

				for (uint32_t k = 0; k < varyingCount; ++k)
				{
					interpolatedScalar[k] = (w * varying0OverW[k] + u * varying1OverW[k] + v * varying2OverW[k]) * correctedW;
				}

				float rgba[4];

				shader->FragmentScalar(interpolatedScalar, uniforms, ubo, ssbo, ssboCount, rgba);

				if (rgba[3] < 0.0f)
				{
					continue;
				}

				glm::vec4 color(rgba[0], rgba[1], rgba[2], rgba[3]);

				if (alphaTestActive && !AlphaTestPasses(color.a, alphaFunc, alphaReference))
				{
					continue;
				}

				if (blendActive || !colorMaskAllOn)
				{
					colorRow[x] = BlendAndMaskScalar(color, colorRow[x], blendActive, blendSource, blendDestination, colorMask);
				}
				else
				{
					colorRow[x] = ObsidianGL::Graphics::PackColor(color);
				}

				if (depthWrite && depthRow)
				{
					depthRow[x] = depth;
				}
			}
		}
	}
#endif

#if defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
	void RasterizeTriangle3D_SSE(const ObsidianGL::Rasterization::TriangleSetup& p_triangleSetup, const float* p_varying0OverW, const float* p_varying1OverW, const float* p_varying2OverW, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const ObsidianGL::Shading::Shader* shader = p_state.Shader;
		const ObsidianGL::Geometry::Triangle& triangle = p_triangleSetup.Triangle;

		const int32_t minX = std::max(triangle.BoundingBox.MinX, p_clipBounds.MinX);
		const int32_t minY = std::max(triangle.BoundingBox.MinY, p_clipBounds.MinY);
		const int32_t maxX = std::min(triangle.BoundingBox.MaxX, p_clipBounds.MaxX);
		const int32_t maxY = std::min(triangle.BoundingBox.MaxY, p_clipBounds.MaxY);

		if (maxX < minX || maxY < minY)
		{
			return;
		}

		const float invW0 = p_triangleSetup.InvW0;
		const float invW1 = p_triangleSetup.InvW1;
		const float invW2 = p_triangleSetup.InvW2;
		const float depth0 = p_triangleSetup.Depth0;
		const float depth1 = p_triangleSetup.Depth1;
		const float depth2 = p_triangleSetup.Depth2;

		const float* varying0OverW = p_varying0OverW;
		const float* varying1OverW = p_varying1OverW;
		const float* varying2OverW = p_varying2OverW;

		const bool depthTest = p_state.DepthTest && currentRenderContext.CurrentDepthBuffer;
		const bool depthWrite = p_state.DepthWrite && currentRenderContext.CurrentDepthBuffer;
		const uint16_t depthFunc = p_state.DepthFunc;
		const bool blendActive = p_state.BlendEnabled;
		const uint16_t blendSource = p_state.BlendSource;
		const uint16_t blendDestination = p_state.BlendDestination;
		const ColorMask colorMask{ .R = p_state.ColorMaskR, .G = p_state.ColorMaskG, .B = p_state.ColorMaskB, .A = p_state.ColorMaskA };
		const bool colorMaskAllOn = colorMask.R && colorMask.G && colorMask.B && colorMask.A;
		const bool alphaTestActive = p_state.AlphaTestEnabled;
		const uint16_t alphaFunc = p_state.AlphaFunc;
		const float alphaReference = p_state.AlphaRef;
		const bool simdBlend = blendActive && blendSource == OGL_SRC_ALPHA && blendDestination == OGL_ONE_MINUS_SRC_ALPHA;
		const bool needsPerPixelWrite = (blendActive && !simdBlend) || !colorMaskAllOn;

		const void* uniforms = p_state.Uniforms;
		const void* ubo = p_state.UBO;
		const void* ssbo = p_state.SSBO;
		const uint32_t ssboCount = p_state.SSBOCount;
		const uint32_t varyingCount = shader->VaryingFloatCount;

		const __m128 inverseW0 = _mm_set1_ps(invW0);
		const __m128 inverseW1 = _mm_set1_ps(invW1);
		const __m128 inverseW2 = _mm_set1_ps(invW2);
		const __m128 depthVertex0 = _mm_set1_ps(depth0);
		const __m128 depthVertex1 = _mm_set1_ps(depth1);
		const __m128 depthVertex2 = _mm_set1_ps(depth2);
		const __m128 zeros = _mm_setzero_ps();
		const __m128 ones = _mm_set1_ps(1.0f);
		const __m128 alphaReferenceVector = _mm_set1_ps(alphaReference);

		const auto baryConst = triangle.PrepareSIMDBarycentricSetup4();

		alignas(16) ObsidianGL::Shading::Float4 interpolatedSimd[OGL_MAX_VARYING_FLOATS];
		alignas(16) ObsidianGL::Shading::Float4 outRGBA[4];

		float interpolatedScalar[OGL_MAX_VARYING_FLOATS];

		for (int32_t y = minY; y <= maxY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			int32_t x = minX;

			for (; x + 3 <= maxX; x += 4)
			{
				__m128 weightU;
				__m128 weightV;
				__m128 weightW;
				__m128 insideMask;

				triangle.ComputeBarycentricCoordinates4(baryConst, x, y, weightW, weightU, weightV, insideMask);

				int insideBits = _mm_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m128 interpolatedDepth = BarycentricInterpolateSSE(weightW, weightU, weightV, depthVertex0, depthVertex1, depthVertex2);

				insideMask = _mm_and_ps(insideMask, InRangeMaskSSE(interpolatedDepth, zeros, ones));

				if (depthTest && depthRow)
				{
					__m128 bufferedDepth = _mm_loadu_ps(&depthRow[x]);
					insideMask = _mm_and_ps(insideMask, DepthPassesSSE(interpolatedDepth, bufferedDepth, depthFunc));
				}

				insideBits = _mm_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m128 oneOverW = BarycentricInterpolateSSE(weightW, weightU, weightV, inverseW0, inverseW1, inverseW2);
				__m128 perspectiveW = _mm_div_ps(ones, oneOverW);

				for (uint32_t k = 0; k < varyingCount; ++k)
				{
					__m128 accumulated = BarycentricInterpolateSSE(weightW, weightU, weightV, _mm_set1_ps(varying0OverW[k]), _mm_set1_ps(varying1OverW[k]), _mm_set1_ps(varying2OverW[k]));

					interpolatedSimd[k].Value = _mm_mul_ps(accumulated, perspectiveW);
				}

				shader->FragmentSimd(interpolatedSimd, uniforms, ubo, ssbo, ssboCount, outRGBA);

				insideMask = _mm_and_ps(insideMask, NotDiscardedMaskSSE(outRGBA[3].Value));
				insideBits = _mm_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m128 red = SaturateSSE(outRGBA[0].Value);
				__m128 green = SaturateSSE(outRGBA[1].Value);
				__m128 blue = SaturateSSE(outRGBA[2].Value);
				__m128 alpha = SaturateSSE(outRGBA[3].Value);

				if (alphaTestActive)
				{
					insideMask = _mm_and_ps(insideMask, AlphaTestSSE(alpha, alphaReferenceVector, alphaFunc));
					insideBits = _mm_movemask_ps(insideMask);

					if (insideBits == 0)
					{
						continue;
					}
				}

				if (needsPerPixelWrite)
				{
					alignas(16) float sourceR[4];
					alignas(16) float sourceG[4];
					alignas(16) float sourceB[4];
					alignas(16) float sourceA[4];
					alignas(16) float depths[4];

					_mm_store_ps(sourceR, red);
					_mm_store_ps(sourceG, green);
					_mm_store_ps(sourceB, blue);
					_mm_store_ps(sourceA, alpha);
					_mm_store_ps(depths, interpolatedDepth);

					for (int i = 0; i < 4; ++i)
					{
						if (insideBits & (1 << i))
						{
							glm::vec4 source(sourceR[i], sourceG[i], sourceB[i], sourceA[i]);

							colorRow[x + i] = BlendAndMaskScalar(source, colorRow[x + i], blendActive, blendSource, blendDestination, colorMask);

							if (depthWrite && depthRow)
							{
								depthRow[x + i] = depths[i];
							}
						}
					}
				}
				else
				{
					if (simdBlend)
					{
						BlendSourceAlphaSSE(red, green, blue, alpha, &colorRow[x]);
					}

					const __m128i packedColor = PackColorSSE(red, green, blue, alpha);

					StoreColorMaskedSSE(&colorRow[x], packedColor, insideMask, insideBits);

					if (depthWrite && depthRow)
					{
						StoreDepthMaskedSSE(&depthRow[x], interpolatedDepth, insideMask, insideBits);
					}
				}
			}

			for (; x <= maxX; ++x)
			{
				float w;
				float u;
				float v;

				if (!triangle.ComputeBarycentricCoordinates(x, y, w, u, v))
				{
					continue;
				}

				const float oneOverW = w * invW0 + u * invW1 + v * invW2;
				const float correctedW = 1.0f / oneOverW;
				const float depth = w * depth0 + u * depth1 + v * depth2;

				if (depth < 0.0f || depth > 1.0f)
				{
					continue;
				}

				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x], depthFunc))
				{
					continue;
				}

				for (uint32_t k = 0; k < varyingCount; ++k)
				{
					interpolatedScalar[k] = (w * varying0OverW[k] + u * varying1OverW[k] + v * varying2OverW[k]) * correctedW;
				}

				float rgba[4];

				shader->FragmentScalar(interpolatedScalar, uniforms, ubo, ssbo, ssboCount, rgba);

				if (rgba[3] < 0.0f)
				{
					continue;
				}

				glm::vec4 color(rgba[0], rgba[1], rgba[2], rgba[3]);

				if (alphaTestActive && !AlphaTestPasses(color.a, alphaFunc, alphaReference))
				{
					continue;
				}

				if (blendActive || !colorMaskAllOn)
				{
					colorRow[x] = BlendAndMaskScalar(color, colorRow[x], blendActive, blendSource, blendDestination, colorMask);
				}
				else
				{
					colorRow[x] = ObsidianGL::Graphics::PackColor(color);
				}

				if (depthWrite && depthRow)
				{
					depthRow[x] = depth;
				}
			}
		}
	}
#endif

	void RasterizeTriangleSetup(const ObsidianGL::Rasterization::TriangleSetup& p_triangleSetup, const float* p_varying0OverW, const float* p_varying1OverW, const float* p_varying2OverW, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
#if defined(OBSIDIAN_USE_AVX2)
		if (p_state.Shader && p_state.Shader->FragmentSimd)
		{
			RasterizeTriangle3D_AVX2(p_triangleSetup, p_varying0OverW, p_varying1OverW, p_varying2OverW, p_state, p_clipBounds);

			return;
		}
#elif defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
		if (p_state.Shader && p_state.Shader->FragmentSimd)
		{
			RasterizeTriangle3D_SSE(p_triangleSetup, p_varying0OverW, p_varying1OverW, p_varying2OverW, p_state, p_clipBounds);

			return;
		}
#endif
		RasterizeTriangle3D_Scalar(p_triangleSetup, p_varying0OverW, p_varying1OverW, p_varying2OverW, p_state, p_clipBounds);
	}

	void RasterizeTriangle3D(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const float* p_varying0, const float* p_varying1, const float* p_varying2, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		if (!currentRenderContext.CurrentColorBuffer || !p_state.Shader)
		{
			return;
		}

		ObsidianGL::Rasterization::TriangleSetup triangleSetup;
		bool swapWinding = false;

		if (!SetupTriangle(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_state, triangleSetup, swapWinding))
		{
			return;
		}

		const float* varying1 = swapWinding ? p_varying2 : p_varying1;
		const float* varying2 = swapWinding ? p_varying1 : p_varying2;

		const uint32_t varyingCount = p_state.Shader->VaryingFloatCount;

		float varying0OverW[OGL_MAX_VARYING_FLOATS];
		float varying1OverW[OGL_MAX_VARYING_FLOATS];
		float varying2OverW[OGL_MAX_VARYING_FLOATS];

		for (uint32_t k = 0; k < varyingCount; ++k)
		{
			varying0OverW[k] = p_varying0[k] * triangleSetup.InvW0;
			varying1OverW[k] = varying1[k] * triangleSetup.InvW1;
			varying2OverW[k] = varying2[k] * triangleSetup.InvW2;
		}

		RasterizeTriangleSetup(triangleSetup, varying0OverW, varying1OverW, varying2OverW, p_state, p_clipBounds);
	}

	glm::vec4 ShadeFragmentScalar(const float* p_varyings, const ObsidianGL::Rasterization::RasterizationState& p_state)
	{
		const ObsidianGL::Shading::Shader* shader = p_state.Shader;

		if (!shader || !shader->FragmentScalar)
		{
			return glm::vec4(1.0f, 1.0f, 1.0f, 1.0f);
		}

		float rgba[4];

		shader->FragmentScalar(p_varyings, p_state.Uniforms, p_state.UBO, p_state.SSBO, p_state.SSBOCount, rgba);

		return glm::vec4(rgba[0], rgba[1], rgba[2], rgba[3]);
	}

	void RasterizePoint(const glm::vec4& p_clipPosition, const float* p_varying, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		if (p_clipPosition.w <= 0.0f)
		{
			return;
		}

		const float invW = 1.0f / p_clipPosition.w;
		const glm::vec3 ndc = glm::vec3(p_clipPosition) * invW;

		const float depth = ndc.z * 0.5f + 0.5f;

		if (depth < 0.0f || depth > 1.0f)
		{
			return;
		}

		const int32_t centerX = static_cast<int32_t>(NdcToScreenX(ndc.x));
		const int32_t centerY = static_cast<int32_t>(NdcToScreenY(ndc.y));

		const int32_t halfSize = std::max(0, static_cast<int32_t>(currentRenderContext.PointSize * 0.5f));

		const bool depthTest = p_state.DepthTest && currentRenderContext.CurrentDepthBuffer;
		const bool depthWrite = p_state.DepthWrite && currentRenderContext.CurrentDepthBuffer;
		const uint16_t depthFunc = p_state.DepthFunc;
		const bool blendActive = p_state.BlendEnabled;
		const uint16_t blendSource = p_state.BlendSource;
		const uint16_t blendDestination = p_state.BlendDestination;
		const ColorMask colorMask{ .R = p_state.ColorMaskR, .G = p_state.ColorMaskG, .B = p_state.ColorMaskB, .A = p_state.ColorMaskA };
		const bool alphaTestActive = p_state.AlphaTestEnabled;

		glm::vec4 color = ShadeFragmentScalar(p_varying, p_state);

		if (color.a < 0.0f)
		{
			return;
		}

		if (alphaTestActive && !AlphaTestPasses(color.a, p_state.AlphaFunc, p_state.AlphaRef))
		{
			return;
		}

		const int32_t minX = std::max(centerX - halfSize, p_clipBounds.MinX);
		const int32_t minY = std::max(centerY - halfSize, p_clipBounds.MinY);
		const int32_t maxX = std::min(centerX + halfSize, p_clipBounds.MaxX);
		const int32_t maxY = std::min(centerY + halfSize, p_clipBounds.MaxY);

		for (int32_t y = minY; y <= maxY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			for (int32_t x = minX; x <= maxX; ++x)
			{
				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x], depthFunc))
				{
					continue;
				}

				colorRow[x] = BlendAndMaskScalar(color, colorRow[x], blendActive, blendSource, blendDestination, colorMask);

				if (depthWrite && depthRow)
				{
					depthRow[x] = depth;
				}
			}
		}
	}

	void RasterizeLine(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const float* p_varying0, const float* p_varying1, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		if (p_clipPosition0.w <= 0.0f || p_clipPosition1.w <= 0.0f)
		{
			return;
		}

		const float invW0 = 1.0f / p_clipPosition0.w;
		const float invW1 = 1.0f / p_clipPosition1.w;

		const glm::vec3 ndc0 = glm::vec3(p_clipPosition0) * invW0;
		const glm::vec3 ndc1 = glm::vec3(p_clipPosition1) * invW1;

		const float screenX0 = NdcToScreenX(ndc0.x);
		const float screenY0 = NdcToScreenY(ndc0.y);
		const float screenX1 = NdcToScreenX(ndc1.x);
		const float screenY1 = NdcToScreenY(ndc1.y);

		const float depth0 = ndc0.z * 0.5f + 0.5f;
		const float depth1 = ndc1.z * 0.5f + 0.5f;

		const bool depthTest = p_state.DepthTest && currentRenderContext.CurrentDepthBuffer;
		const bool depthWrite = p_state.DepthWrite && currentRenderContext.CurrentDepthBuffer;
		const uint16_t depthFunc = p_state.DepthFunc;
		const bool blendActive = p_state.BlendEnabled;
		const uint16_t blendSource = p_state.BlendSource;
		const uint16_t blendDestination = p_state.BlendDestination;
		const ColorMask colorMask{ .R = p_state.ColorMaskR, .G = p_state.ColorMaskG, .B = p_state.ColorMaskB, .A = p_state.ColorMaskA };
		const bool alphaTestActive = p_state.AlphaTestEnabled;
		const uint16_t alphaFunc = p_state.AlphaFunc;
		const float alphaReference = p_state.AlphaRef;

		const ObsidianGL::Shading::Shader* shader = p_state.Shader;

		if (!shader || !shader->FragmentScalar)
		{
			return;
		}

		const uint32_t varyingCount = shader->VaryingFloatCount;

		const float deltaX = screenX1 - screenX0;
		const float deltaY = screenY1 - screenY0;
		const float steps = std::max(std::abs(deltaX), std::abs(deltaY));

		if (steps < 1.0f)
		{
			RasterizePoint(p_clipPosition0, p_varying0, p_state, p_clipBounds);

			return;
		}

		const int32_t stepCount = static_cast<int32_t>(steps);

		float interpolated[OGL_MAX_VARYING_FLOATS];

		for (int32_t i = 0; i <= stepCount; ++i)
		{
			const float t = static_cast<float>(i) / steps;

			const int32_t x = static_cast<int32_t>(screenX0 + deltaX * t);
			const int32_t y = static_cast<int32_t>(screenY0 + deltaY * t);

			if (x < p_clipBounds.MinX || x > p_clipBounds.MaxX || y < p_clipBounds.MinY || y > p_clipBounds.MaxY)
			{
				continue;
			}

			const float depth = depth0 + (depth1 - depth0) * t;

			if (depth < 0.0f || depth > 1.0f)
			{
				continue;
			}

			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x], depthFunc))
			{
				continue;
			}

			for (uint32_t k = 0; k < varyingCount; ++k)
			{
				interpolated[k] = p_varying0[k] + (p_varying1[k] - p_varying0[k]) * t;
			}

			glm::vec4 color = ShadeFragmentScalar(interpolated, p_state);

			if (color.a < 0.0f)
			{
				continue;
			}

			if (alphaTestActive && !AlphaTestPasses(color.a, alphaFunc, alphaReference))
			{
				continue;
			}

			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));

			colorRow[x] = BlendAndMaskScalar(color, colorRow[x], blendActive, blendSource, blendDestination, colorMask);

			if (depthWrite && depthRow)
			{
				depthRow[x] = depth;
			}
		}
	}

	void RasterizeTriangleWireframe(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const float* p_varying0, const float* p_varying1, const float* p_varying2, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		RasterizeLine(p_clipPosition0, p_clipPosition1, p_varying0, p_varying1, p_state, p_clipBounds);
		RasterizeLine(p_clipPosition1, p_clipPosition2, p_varying1, p_varying2, p_state, p_clipBounds);
		RasterizeLine(p_clipPosition2, p_clipPosition0, p_varying2, p_varying0, p_state, p_clipBounds);
	}

	void RasterizeTrianglePoints(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const float* p_varying0, const float* p_varying1, const float* p_varying2, const ObsidianGL::Rasterization::RasterizationState& p_state, const ObsidianGL::Geometry::BoundingBox2D& p_clipBounds)
	{
		RasterizePoint(p_clipPosition0, p_varying0, p_state, p_clipBounds);
		RasterizePoint(p_clipPosition1, p_varying1, p_state, p_clipBounds);
		RasterizePoint(p_clipPosition2, p_varying2, p_state, p_clipBounds);
	}

	uint16_t DeterminePolygonMode(const glm::vec2& p_screen0, const glm::vec2& p_screen1, const glm::vec2& p_screen2)
	{
		const float area = (p_screen1.x - p_screen0.x) * (p_screen2.y - p_screen0.y) - (p_screen1.y - p_screen0.y) * (p_screen2.x - p_screen0.x);

		const bool isFrontFacing = (currentRenderContext.FrontFace == OGL_CCW) ? (area < 0.0f) : (area > 0.0f);

		return isFrontFacing ? currentRenderContext.PolygonModeFront : currentRenderContext.PolygonModeBack;
	}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	uint32_t AppendPrimitiveVaryings(const float* const* p_sources, uint32_t p_vertexCount)
	{
		return AppendFrameVaryings(p_sources, p_vertexCount, currentVaryingFloatCount);
	}

	void BinTrianglePrimitive(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const float* p_varying0, const float* p_varying1, const float* p_varying2)
	{
		const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;

		ObsidianGL::Rasterization::TriangleSetup triangleSetup;
		bool swapWinding = false;

		if (!SetupTriangle(p_clipPosition0, p_clipPosition1, p_clipPosition2, currentRasterizationState, triangleSetup, swapWinding))
		{
			return;
		}

		const float* sources[3] = { p_varying0, swapWinding ? p_varying2 : p_varying1, swapWinding ? p_varying1 : p_varying2 };
		const float scales[3] = { triangleSetup.InvW0, triangleSetup.InvW1, triangleSetup.InvW2 };

		// TODO: we store 3 full varying sets per triangle with zero vertex sharing, so a shared vertex gets duplicated once per triangle it touches, this bloats the pool a lot, rework

		ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

		primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::TRIANGLE;
		primitive.VaryingOffset = AppendFrameVaryingsScaled(sources, scales, 3, currentVaryingFloatCount);
		primitive.MinX = std::max(0, triangleSetup.Triangle.BoundingBox.MinX);
		primitive.MinY = std::max(0, triangleSetup.Triangle.BoundingBox.MinY);
		primitive.MaxX = std::min(static_cast<int32_t>(frameBufferWidth - 1), triangleSetup.Triangle.BoundingBox.MaxX);
		primitive.MaxY = std::min(static_cast<int32_t>(frameBufferHeight - 1), triangleSetup.Triangle.BoundingBox.MaxY);
		primitive.TriangleSetup = triangleSetup;
		primitive.RasterizationState = currentRasterizationState;
		EmitBinnedPrimitive(primitive);
	}

	void BinLinePrimitive(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const float* p_varying0, const float* p_varying1)
	{
		if (p_clipPosition0.w <= 0.0f || p_clipPosition1.w <= 0.0f)
		{
			return;
		}

		const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;
		const float lineHalf = currentRenderContext.LineWidth * 0.5f + 1.0f;

		const float* sources[2] = { p_varying0, p_varying1 };

		const float screen0X = NdcToScreenX(p_clipPosition0.x / p_clipPosition0.w);
		const float screen0Y = NdcToScreenY(p_clipPosition0.y / p_clipPosition0.w);
		const float screen1X = NdcToScreenX(p_clipPosition1.x / p_clipPosition1.w);
		const float screen1Y = NdcToScreenY(p_clipPosition1.y / p_clipPosition1.w);

		const float screenMinX = std::min(screen0X, screen1X) - lineHalf;
		const float screenMaxX = std::max(screen0X, screen1X) + lineHalf;
		const float screenMinY = std::min(screen0Y, screen1Y) - lineHalf;
		const float screenMaxY = std::max(screen0Y, screen1Y) + lineHalf;

		ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

		primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::LINE;
		primitive.ClipPos[0] = p_clipPosition0; primitive.ClipPos[1] = p_clipPosition1;
		primitive.VaryingOffset = AppendPrimitiveVaryings(sources, 2);
		primitive.MinX = std::max(0, static_cast<int32_t>(std::floor(screenMinX)));
		primitive.MinY = std::max(0, static_cast<int32_t>(std::floor(screenMinY)));
		primitive.MaxX = std::min(static_cast<int32_t>(frameBufferWidth - 1), static_cast<int32_t>(std::ceil(screenMaxX)));
		primitive.MaxY = std::min(static_cast<int32_t>(frameBufferHeight - 1), static_cast<int32_t>(std::ceil(screenMaxY)));
		primitive.RasterizationState = currentRasterizationState;
		EmitBinnedPrimitive(primitive);
	}

	void BinPointPrimitive(const glm::vec4& p_clipPosition, const float* p_varying)
	{
		if (p_clipPosition.w <= 0.0f)
		{
			return;
		}

		const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;
		const float pointHalf = currentRenderContext.PointSize * 0.5f + 1.0f;

		const float* sources[1] = { p_varying };

		const float sx = NdcToScreenX(p_clipPosition.x / p_clipPosition.w);
		const float sy = NdcToScreenY(p_clipPosition.y / p_clipPosition.w);

		const float screenMinX = sx - pointHalf;
		const float screenMaxX = sx + pointHalf;
		const float screenMinY = sy - pointHalf;
		const float screenMaxY = sy + pointHalf;

		ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

		primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::POINT;
		primitive.ClipPos[0] = p_clipPosition;
		primitive.VaryingOffset = AppendPrimitiveVaryings(sources, 1);
		primitive.MinX = std::max(0, static_cast<int32_t>(std::floor(screenMinX)));
		primitive.MinY = std::max(0, static_cast<int32_t>(std::floor(screenMinY)));
		primitive.MaxX = std::min(static_cast<int32_t>(frameBufferWidth - 1), static_cast<int32_t>(std::ceil(screenMaxX)));
		primitive.MaxY = std::min(static_cast<int32_t>(frameBufferHeight - 1), static_cast<int32_t>(std::ceil(screenMaxY)));
		primitive.RasterizationState = currentRasterizationState;
		EmitBinnedPrimitive(primitive);
	}
#endif

	void DispatchTriangle(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const float* p_varying0, const float* p_varying1, const float* p_varying2)
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileRasterizerInstance.Initialized)
		{
			uint16_t effectiveMode = OGL_FILL;

			if (currentRenderContext.PolygonModeFront != OGL_FILL || currentRenderContext.PolygonModeBack != OGL_FILL)
			{
				const float w0 = p_clipPosition0.w;
				const float w1 = p_clipPosition1.w;
				const float w2 = p_clipPosition2.w;

				if (w0 > 0.0f && w1 > 0.0f && w2 > 0.0f)
				{
					const glm::vec2 screenVertex0(NdcToScreenX(p_clipPosition0.x / w0), NdcToScreenY(p_clipPosition0.y / w0));
					const glm::vec2 screenVertex1(NdcToScreenX(p_clipPosition1.x / w1), NdcToScreenY(p_clipPosition1.y / w1));
					const glm::vec2 screenVertex2(NdcToScreenX(p_clipPosition2.x / w2), NdcToScreenY(p_clipPosition2.y / w2));

					effectiveMode = DeterminePolygonMode(screenVertex0, screenVertex1, screenVertex2);
				}
			}

			if (effectiveMode == OGL_FILL)
			{
				BinTrianglePrimitive(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2);

				return;
			}
			else if (effectiveMode == OGL_LINE)
			{
				BinLinePrimitive(p_clipPosition0, p_clipPosition1, p_varying0, p_varying1);
				BinLinePrimitive(p_clipPosition1, p_clipPosition2, p_varying1, p_varying2);
				BinLinePrimitive(p_clipPosition2, p_clipPosition0, p_varying2, p_varying0);

				return;
			}
			else
			{
				BinPointPrimitive(p_clipPosition0, p_varying0);
				BinPointPrimitive(p_clipPosition1, p_varying1);
				BinPointPrimitive(p_clipPosition2, p_varying2);

				return;
			}
		}
#endif

		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const ObsidianGL::Geometry::BoundingBox2D fullBounds = FullFrameBounds();

		if (currentRenderContext.PolygonModeFront == OGL_FILL && currentRenderContext.PolygonModeBack == OGL_FILL)
		{
			RasterizeTriangle3D(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);

			return;
		}

		const float w0 = p_clipPosition0.w;
		const float w1 = p_clipPosition1.w;
		const float w2 = p_clipPosition2.w;

		if (w0 <= 0.0f || w1 <= 0.0f || w2 <= 0.0f)
		{
			switch (currentRenderContext.PolygonModeFront)
			{
			case OGL_FILL:
				RasterizeTriangle3D(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);
				break;

			case OGL_LINE:
				RasterizeTriangleWireframe(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);
				break;

			case OGL_POINT:
				RasterizeTrianglePoints(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);
				break;
			}

			return;
		}

		const glm::vec2 screenVertex0(NdcToScreenX(p_clipPosition0.x / w0), NdcToScreenY(p_clipPosition0.y / w0));
		const glm::vec2 screenVertex1(NdcToScreenX(p_clipPosition1.x / w1), NdcToScreenY(p_clipPosition1.y / w1));
		const glm::vec2 screenVertex2(NdcToScreenX(p_clipPosition2.x / w2), NdcToScreenY(p_clipPosition2.y / w2));

		const uint16_t mode = DeterminePolygonMode(screenVertex0, screenVertex1, screenVertex2);

		if (mode == OGL_LINE)
		{
			RasterizeTriangleWireframe(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);
		}
		else if (mode == OGL_POINT)
		{
			RasterizeTrianglePoints(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);
		}
		else
		{
			RasterizeTriangle3D(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2, currentRasterizationState, fullBounds);
		}
	}

	void ClipAndRasterizeTriangle(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const float* p_varying0, const float* p_varying1, const float* p_varying2)
	{
		uint8_t code0 = ObsidianGL::Geometry::Clipper::ComputeOutcode(p_clipPosition0);
		uint8_t code1 = ObsidianGL::Geometry::Clipper::ComputeOutcode(p_clipPosition1);
		uint8_t code2 = ObsidianGL::Geometry::Clipper::ComputeOutcode(p_clipPosition2);

		if ((code0 | code1 | code2) == ObsidianGL::Geometry::Clipper::OUTCODE_INSIDE)
		{
			DispatchTriangle(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_varying0, p_varying1, p_varying2);

			return;
		}

		if ((code0 & code1 & code2) != ObsidianGL::Geometry::Clipper::OUTCODE_INSIDE)
		{
			return;
		}

		const uint32_t varyingCount = currentVaryingFloatCount;

		ObsidianGL::Geometry::Clipper::ActiveVaryingFloatCount = varyingCount;

		ObsidianGL::Geometry::ClipVertex v0;
		v0.Position = p_clipPosition0;

		ObsidianGL::Geometry::ClipVertex v1;
		v1.Position = p_clipPosition1;

		ObsidianGL::Geometry::ClipVertex v2;
		v2.Position = p_clipPosition2;

		for (uint32_t s = 0; s < varyingCount; ++s)
		{
			v0.Varyings[s] = p_varying0[s];
			v1.Varyings[s] = p_varying1[s];
			v2.Varyings[s] = p_varying2[s];
		}

		ObsidianGL::Geometry::ClipPolygon clippedPolygon;

		if (!ObsidianGL::Geometry::Clipper::ClipTriangle(v0, v1, v2, clippedPolygon))
		{
			return;
		}

		for (uint8_t i = 1; i + 1 < clippedPolygon.VertexCount; ++i)
		{
			DispatchTriangle(
				clippedPolygon.Vertices[0].Position,
				clippedPolygon.Vertices[i].Position,
				clippedPolygon.Vertices[i + 1].Position,
				clippedPolygon.Vertices[0].Varyings,
				clippedPolygon.Vertices[i].Varyings,
				clippedPolygon.Vertices[i + 1].Varyings
			);
		}
	}

	thread_local std::vector<glm::vec4> clipPositions;
	thread_local std::vector<float> vertexVaryings;

	void ProcessDrawCommand(const ObsidianGL::DrawCommand& p_command)
	{
		const ObsidianGL::PipelineVertex* vertices = nullptr;
		uint32_t vertexCount = 0;

		if (p_command.VertexBuffer > 0)
		{
			ObsidianGL::BufferObject* buffer = bufferPool.Get(p_command.VertexBuffer);

			if (!buffer || !buffer->Data)
			{
				return;
			}

			const auto* allVertices = reinterpret_cast<const ObsidianGL::PipelineVertex*>(buffer->Data);
			const uint32_t totalVertices = buffer->Size / sizeof(ObsidianGL::PipelineVertex);

			if (p_command.IndexBuffer > 0 && p_command.IndexCount > 0)
			{
				vertices = allVertices;
				vertexCount = totalVertices;
			}
			else if (p_command.VertexCount > 0)
			{
				if (p_command.VertexOffset + p_command.VertexCount > totalVertices)
				{
					return;
				}

				vertices = allVertices + p_command.VertexOffset;
				vertexCount = p_command.VertexCount;
			}
			else
			{
				return;
			}
		}

		if (!vertices || vertexCount == 0)
		{
			return;
		}

		const ObsidianGL::Shading::Shader* shader = p_command.Shader;

		if (!shader || !shader->Vertex)
		{
			return;
		}

		ObsidianGL::Buffers::ColorBuffer* savedColor = currentRenderContext.CurrentColorBuffer;
		ObsidianGL::Buffers::DepthBuffer* savedDepth = currentRenderContext.CurrentDepthBuffer;

		if (p_command.Target > 0)
		{
			ObsidianGL::RenderTarget* renderTarget = renderTargetPool.Get(p_command.Target);

			if (renderTarget && renderTarget->ColorBuffer && renderTarget->DepthBuffer)
			{
				currentRenderContext.CurrentColorBuffer = renderTarget->ColorBuffer;
				currentRenderContext.CurrentDepthBuffer = renderTarget->DepthBuffer;
			}
		}

		uint8_t state = 0;

		if (p_command.DepthTest) state |= OGL_DEPTH_TEST;

		if (p_command.DepthWrite) state |= OGL_DEPTH_WRITE;

		if (p_command.CullEnabled) state |= OGL_CULL_FACE;

		if (p_command.Blend) state |= OGL_BLEND;

		if (p_command.AlphaTestEnabled) state |= OGL_ALPHA_TEST;

		currentRenderContext.State = state;

		currentRenderContext.DepthFunc = p_command.DepthFunc;
		currentRenderContext.CullFace = p_command.CullFace;
		currentRenderContext.FrontFace = p_command.FrontFace;
		currentRenderContext.PolygonModeFront = p_command.PolygonModeFront;
		currentRenderContext.PolygonModeBack = p_command.PolygonModeBack;
		currentRenderContext.BlendSource = p_command.BlendSource;
		currentRenderContext.BlendDestination = p_command.BlendDestination;
		currentRenderContext.AlphaFunc = p_command.AlphaFunc;
		currentRenderContext.AlphaRef = p_command.AlphaRef;
		currentRenderContext.ColorMaskR = p_command.ColorMaskR;
		currentRenderContext.ColorMaskG = p_command.ColorMaskG;
		currentRenderContext.ColorMaskB = p_command.ColorMaskB;
		currentRenderContext.ColorMaskA = p_command.ColorMaskA;
		currentRenderContext.PointSize = p_command.PointSize;
		currentRenderContext.LineWidth = p_command.LineWidth;

		if (p_command.ViewportWidth > 0 && p_command.ViewportHeight > 0)
		{
			currentRenderContext.ViewportX = p_command.ViewportX;
			currentRenderContext.ViewportY = p_command.ViewportY;
			currentRenderContext.ViewportWidth = p_command.ViewportWidth;
			currentRenderContext.ViewportHeight = p_command.ViewportHeight;
		}

		if (!currentRenderContext.CurrentColorBuffer)
		{
			currentRenderContext.CurrentColorBuffer = savedColor;
			currentRenderContext.CurrentDepthBuffer = savedDepth;

			return;
		}

		thread_local std::vector<uint32_t> drawIndices;

		const uint32_t* drawIndexData = nullptr;
		size_t streamVertexCount = vertexCount;

		if (p_command.IndexBuffer > 0 && p_command.IndexCount > 0)
		{
			ObsidianGL::BufferObject* indexBufferObject = bufferPool.Get(p_command.IndexBuffer);

			if (!indexBufferObject || !indexBufferObject->Data)
			{
				currentRenderContext.CurrentColorBuffer = savedColor;
				currentRenderContext.CurrentDepthBuffer = savedDepth;

				return;
			}

			const uint32_t* indices = reinterpret_cast<const uint32_t*>(indexBufferObject->Data);
			const uint32_t maxIndex = indexBufferObject->Size / sizeof(uint32_t);
			const uint32_t indexCount = std::min(p_command.IndexCount, maxIndex);

			drawIndices.clear();
			drawIndices.reserve(indexCount);

			for (uint32_t i = 0; i < indexCount; ++i)
			{
				uint32_t idx = indices[i];

				if (idx < vertexCount)
				{
					drawIndices.push_back(idx);
				}
			}

			drawIndexData = drawIndices.data();
			streamVertexCount = drawIndices.size();

			if (streamVertexCount == 0)
			{
				currentRenderContext.CurrentColorBuffer = savedColor;
				currentRenderContext.CurrentDepthBuffer = savedDepth;

				return;
			}
		}

		const uint32_t varyingCount = shader->VaryingFloatCount;

		clipPositions.clear();
		clipPositions.resize(vertexCount);
		vertexVaryings.assign(static_cast<size_t>(vertexCount) * varyingCount, 0.0f);

		for (uint32_t i = 0; i < vertexCount; ++i)
		{
			clipPositions[i] = shader->Vertex(&vertices[i], p_command.Uniforms, p_command.UBO, vertexVaryings.data() + static_cast<size_t>(i) * varyingCount);
		}

		currentRasterizationState.Shader = shader;
		currentRasterizationState.Uniforms = p_command.Uniforms;
		currentRasterizationState.UBO = p_command.UBO;
		currentRasterizationState.SSBO = p_command.SSBO;
		currentRasterizationState.SSBOCount = p_command.SSBOCount;
		currentRasterizationState.DepthTest = p_command.DepthTest && currentRenderContext.CurrentDepthBuffer;
		currentRasterizationState.DepthWrite = p_command.DepthWrite && currentRenderContext.CurrentDepthBuffer;
		currentRasterizationState.DepthFunc = p_command.DepthFunc;
		currentRasterizationState.BlendEnabled = p_command.Blend;
		currentRasterizationState.BlendSource = p_command.BlendSource;
		currentRasterizationState.BlendDestination = p_command.BlendDestination;
		currentRasterizationState.ColorMaskR = p_command.ColorMaskR;
		currentRasterizationState.ColorMaskG = p_command.ColorMaskG;
		currentRasterizationState.ColorMaskB = p_command.ColorMaskB;
		currentRasterizationState.ColorMaskA = p_command.ColorMaskA;
		currentRasterizationState.CullEnabled = p_command.CullEnabled;
		currentRasterizationState.CullFace = p_command.CullFace;
		currentRasterizationState.FrontFace = p_command.FrontFace;
		currentRasterizationState.AlphaTestEnabled = p_command.AlphaTestEnabled;
		currentRasterizationState.AlphaFunc = p_command.AlphaFunc;
		currentRasterizationState.AlphaRef = p_command.AlphaRef;
		currentVaryingFloatCount = varyingCount;

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		ClaimFrameSlots(static_cast<uint32_t>(streamVertexCount / 3) * 2 + 2, varyingCount);
#endif

		auto VaryingPointer = [&](size_t p_index)
			{
				return vertexVaryings.data() + p_index * varyingCount;
			};

		auto ProcessTriangle = [&](size_t index0, size_t index1, size_t index2)
			{
				ClipAndRasterizeTriangle(
					clipPositions[index0], clipPositions[index1], clipPositions[index2],
					VaryingPointer(index0), VaryingPointer(index1), VaryingPointer(index2));
			};

		auto ProcessLine = [&](size_t index0, size_t index1)
			{
				ObsidianGL::Geometry::ClipVertex cv0;
				cv0.Position = clipPositions[index0];

				ObsidianGL::Geometry::ClipVertex cv1;
				cv1.Position = clipPositions[index1];

				const float* source0 = VaryingPointer(index0);
				const float* source1 = VaryingPointer(index1);

				for (uint32_t s = 0; s < varyingCount; ++s)
				{
					cv0.Varyings[s] = source0[s];
					cv1.Varyings[s] = source1[s];
				}

				ObsidianGL::Geometry::Clipper::ActiveVaryingFloatCount = varyingCount;

				if (!ObsidianGL::Geometry::Clipper::ClipLine(cv0, cv1))
				{
					return;
				}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
				if (tileRasterizerInstance.Initialized)
				{
					BinLinePrimitive(cv0.Position, cv1.Position, cv0.Varyings, cv1.Varyings);

					return;
				}
#endif

				RasterizeLine(cv0.Position, cv1.Position, cv0.Varyings, cv1.Varyings, currentRasterizationState, FullFrameBounds());
			};

		auto ProcessPoint = [&](size_t index0)
			{
				if (!ObsidianGL::Geometry::Clipper::ClipPoint(clipPositions[index0]))
				{
					return;
				}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
				if (tileRasterizerInstance.Initialized)
				{
					BinPointPrimitive(clipPositions[index0], VaryingPointer(index0));

					return;
				}
#endif

				RasterizePoint(clipPositions[index0], VaryingPointer(index0), currentRasterizationState, FullFrameBounds());
			};

		auto ResolveVertex = [&](size_t p_streamIndex)
			{
				return drawIndexData ? static_cast<size_t>(drawIndexData[p_streamIndex]) : p_streamIndex;
			};

		switch (p_command.Mode)
		{
		case OGL_TRIANGLES:
			for (size_t i = 0; i + 2 < streamVertexCount; i += 3)
			{
				ProcessTriangle(ResolveVertex(i), ResolveVertex(i + 1), ResolveVertex(i + 2));
			}
			break;

		case OGL_QUADS:
			for (size_t i = 0; i + 3 < streamVertexCount; i += 4)
			{
				ProcessTriangle(ResolveVertex(i), ResolveVertex(i + 1), ResolveVertex(i + 2));
				ProcessTriangle(ResolveVertex(i), ResolveVertex(i + 2), ResolveVertex(i + 3));
			}
			break;

		case OGL_TRIANGLE_STRIP:
			for (size_t i = 0; i + 2 < streamVertexCount; ++i)
			{
				if (i % 2 == 0)
				{
					ProcessTriangle(ResolveVertex(i), ResolveVertex(i + 1), ResolveVertex(i + 2));
				}
				else
				{
					ProcessTriangle(ResolveVertex(i + 1), ResolveVertex(i), ResolveVertex(i + 2));
				}
			}
			break;

		case OGL_TRIANGLE_FAN:
			for (size_t i = 1; i + 1 < streamVertexCount; ++i)
			{
				ProcessTriangle(ResolveVertex(0), ResolveVertex(i), ResolveVertex(i + 1));
			}
			break;

		case OGL_LINES:
			for (size_t i = 0; i + 1 < streamVertexCount; i += 2)
			{
				ProcessLine(ResolveVertex(i), ResolveVertex(i + 1));
			}
			break;

		case OGL_POINTS:
			for (size_t i = 0; i < streamVertexCount; ++i)
			{
				ProcessPoint(ResolveVertex(i));
			}
			break;

		default:
			for (size_t i = 0; i + 2 < streamVertexCount; i += 3)
			{
				ProcessTriangle(ResolveVertex(i), ResolveVertex(i + 1), ResolveVertex(i + 2));
			}
			break;
		}

		currentRasterizationState = {};
		currentVaryingFloatCount = 0;

		if (p_command.Target > 0)
		{
			currentRenderContext.CurrentColorBuffer = savedColor;
			currentRenderContext.CurrentDepthBuffer = savedDepth;
		}
	}

}

namespace
{
	void InternalSetClearColor(float p_r, float p_g, float p_b, float p_a)
	{
		if (currentRenderContext.BackBuffer)
		{
			currentRenderContext.BackBuffer->ColorBuffer.SetClearColor(p_r, p_g, p_b, p_a);
		}

		if (currentRenderContext.FrontBuffer)
		{
			currentRenderContext.FrontBuffer->ColorBuffer.SetClearColor(p_r, p_g, p_b, p_a);
		}
	}

	void InternalClear(uint8_t p_flags)
	{

		if ((p_flags & OGL_COLOR_BUFFER_BIT) && currentRenderContext.CurrentColorBuffer)
		{
			currentRenderContext.CurrentColorBuffer->Clear();
		}

		if ((p_flags & OGL_DEPTH_BUFFER_BIT) && currentRenderContext.CurrentDepthBuffer)
		{
			currentRenderContext.CurrentDepthBuffer->Clear();
		}
	}

	void TileRasterizeCallback(uint32_t p_primitiveIndex, int32_t p_tileMinX, int32_t p_tileMinY, int32_t p_tileMaxX, int32_t p_tileMaxY)
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		const ObsidianGL::Rasterization::Tiling::BinnedPrimitive& primitive = framePrimitives[p_primitiveIndex];
		const float* varyingBase = frameVaryingPool.data() + primitive.VaryingOffset;

		currentRenderContext.CurrentColorBuffer = frameRasterColorBuffer;
		currentRenderContext.CurrentDepthBuffer = frameRasterDepthBuffer;
		currentRenderContext.ViewportX = frameRasterViewportX;
		currentRenderContext.ViewportY = frameRasterViewportY;
		currentRenderContext.ViewportWidth = frameRasterViewportWidth;
		currentRenderContext.ViewportHeight = frameRasterViewportHeight;
		currentRenderContext.PointSize = frameRasterPointSize;
		currentRenderContext.LineWidth = frameRasterLineWidth;

		const ObsidianGL::Geometry::BoundingBox2D tileBounds{ p_tileMinX, p_tileMinY, p_tileMaxX, p_tileMaxY };

		const uint32_t varyingCount = primitive.RasterizationState.Shader ? primitive.RasterizationState.Shader->VaryingFloatCount : 0;

		switch (primitive.Type)
		{
		case ObsidianGL::Rasterization::Tiling::EPrimitiveType::TRIANGLE:
			RasterizeTriangleSetup(
				primitive.TriangleSetup,
				varyingBase, varyingBase + varyingCount, varyingBase + 2 * varyingCount,
				primitive.RasterizationState, tileBounds);
			break;

		case ObsidianGL::Rasterization::Tiling::EPrimitiveType::LINE:
			RasterizeLine(
				primitive.ClipPos[0], primitive.ClipPos[1],
				varyingBase, varyingBase + varyingCount,
				primitive.RasterizationState, tileBounds);
			break;

		case ObsidianGL::Rasterization::Tiling::EPrimitiveType::POINT:
			RasterizePoint(
				primitive.ClipPos[0], varyingBase,
				primitive.RasterizationState, tileBounds);
			break;
		}
#endif
	}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	void AssembleTileBins()
	{
		for (WorkerBin* bin : workerBins)
		{
			if (bin->ResetGeneration != frameGeneration)
			{
				continue;
			}

			for (const TileEntry& entry : bin->TileEntries)
			{
				tileRasterizerInstance.TileBins[entry.Tile].push_back(entry.Reference);
			}
		}

		for (std::vector<ObsidianGL::Rasterization::Tiling::TileReference>& tileBin : tileRasterizerInstance.TileBins)
		{
			if (tileBin.size() > 1)
			{
				std::sort(tileBin.begin(), tileBin.end());
			}
		}
	}
#endif

	void InternalEndFrame()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileRasterizerInstance.Initialized && currentRenderContext.CurrentColorBuffer)
		{
			AssembleTileBins();

			frameRasterColorBuffer = currentRenderContext.CurrentColorBuffer;
			frameRasterDepthBuffer = currentRenderContext.CurrentDepthBuffer;
			frameRasterViewportX = currentRenderContext.ViewportX;
			frameRasterViewportY = currentRenderContext.ViewportY;
			frameRasterViewportWidth = currentRenderContext.ViewportWidth;
			frameRasterViewportHeight = currentRenderContext.ViewportHeight;
			frameRasterPointSize = currentRenderContext.PointSize;
			frameRasterLineWidth = currentRenderContext.LineWidth;

			tileRasterizerInstance.Flush(&TileRasterizeCallback, currentRenderContext.CurrentColorBuffer);
		}

		framePrimitiveCount.store(0, std::memory_order_relaxed);
		frameVaryingCount.store(0, std::memory_order_relaxed);
		frameDrawIndex = 0;
		++frameGeneration;
#endif
	}

	void InternalSwapBuffers()
	{
		InternalEndFrame();

		std::swap(currentRenderContext.BackBuffer, currentRenderContext.FrontBuffer);

		currentRenderContext.CurrentColorBuffer = currentRenderContext.BackBuffer ? &currentRenderContext.BackBuffer->ColorBuffer : nullptr;
		currentRenderContext.CurrentDepthBuffer = currentRenderContext.BackBuffer ? &currentRenderContext.BackBuffer->DepthBuffer : nullptr;
	}

	void FlushDrawBatch(const std::vector<const ObsidianGL::DrawCommand*>& p_batch)
	{
		if (p_batch.empty())
		{
			return;
		}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (!tileRasterizerInstance.Initialized || !currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const uint32_t count = static_cast<uint32_t>(p_batch.size());

		size_t blockPrimitives = 0;
		size_t blockVaryingFloats = 0;

		for (uint32_t i = 0; i < count; ++i)
		{
			const ObsidianGL::DrawCommand* command = p_batch[i];
			const uint32_t streamVertices = command->IndexCount > 0 ? command->IndexCount : command->VertexCount;
			// TODO: this over-reserves way too much (roughly 2x the real primitive count), need to rework
			const uint32_t drawMaxPrimitives = (streamVertices / 3) * 2 + 2;

			blockPrimitives += drawMaxPrimitives;

			if (command->Shader)
			{
				blockVaryingFloats += static_cast<size_t>(drawMaxPrimitives) * 3 * command->Shader->VaryingFloatCount;
			}
		}

		const size_t primitivesNeeded = static_cast<size_t>(framePrimitiveCount.load(std::memory_order_relaxed)) + blockPrimitives;
		const size_t varyingsNeeded = static_cast<size_t>(frameVaryingCount.load(std::memory_order_relaxed)) + blockVaryingFloats;

		// TODO: these pools only ever grow and never shrink, so they hold the worst-case scene forever, way too big need to rework
		if (framePrimitives.size() < primitivesNeeded)
		{
			framePrimitives.resize(primitivesNeeded);
		}

		if (frameVaryingPool.size() < varyingsNeeded)
		{
			frameVaryingPool.resize(varyingsNeeded);
		}

		const uint32_t base = frameDrawIndex;
		frameDrawIndex += count;

		if (tileRasterizerInstance.Pool.GetThreadCount() > 0 && count > 1)
		{
			const RenderContext snapshot = currentRenderContext;

			tileRasterizerInstance.Pool.ParallelFor(count, [&snapshot, &p_batch, base](uint32_t p_index)
				{
					currentRenderContext = snapshot;
					currentDrawIndex = base + p_index;

					AcquireThreadBin();
					ProcessDrawCommand(*p_batch[p_index]);
				});

			currentRenderContext = snapshot;
		}
		else
		{
			for (uint32_t i = 0; i < count; ++i)
			{
				currentDrawIndex = base + i;

				AcquireThreadBin();
				ProcessDrawCommand(*p_batch[i]);
			}
		}
#else
		for (const ObsidianGL::DrawCommand* command : p_batch)
		{
			ProcessDrawCommand(*command);
		}
#endif
	}
}

void ObsidianGL::Dispatch(const DrawCommand& p_command)
{
	// TODO: allocating a whole vector just to pass one command is dumb, rework to avoid the per-call heap alloc
	std::vector<const DrawCommand*> batch{ &p_command };
	FlushDrawBatch(batch);
}

void ObsidianGL::Initialize(uint16_t p_width, uint16_t p_height)
{
	currentRenderContext.BackBuffer = new Buffers::Framebuffer(p_width, p_height);
	currentRenderContext.FrontBuffer = new Buffers::Framebuffer(p_width, p_height);
	currentRenderContext.CurrentColorBuffer = &currentRenderContext.BackBuffer->ColorBuffer;
	currentRenderContext.CurrentDepthBuffer = &currentRenderContext.BackBuffer->DepthBuffer;

	currentRenderContext.BackBuffer->Clear(OGL_COLOR_BUFFER_BIT | OGL_DEPTH_BUFFER_BIT);
	currentRenderContext.FrontBuffer->Clear(OGL_COLOR_BUFFER_BIT | OGL_DEPTH_BUFFER_BIT);

	currentRenderContext.ViewportX = 0;
	currentRenderContext.ViewportY = 0;
	currentRenderContext.ViewportWidth = p_width;
	currentRenderContext.ViewportHeight = p_height;

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	{
		uint32_t threadCount = std::max(1u, std::thread::hardware_concurrency());

		tileRasterizerInstance.Initialize(p_width, p_height, threadCount);
	}
#endif
}

void ObsidianGL::Resize(uint16_t p_width, uint16_t p_height)
{
	if (p_width == 0 || p_height == 0 || !currentRenderContext.BackBuffer || !currentRenderContext.FrontBuffer)
	{
		return;
	}

	currentRenderContext.BackBuffer->Resize(p_width, p_height);
	currentRenderContext.FrontBuffer->Resize(p_width, p_height);

	currentRenderContext.CurrentColorBuffer = &currentRenderContext.BackBuffer->ColorBuffer;
	currentRenderContext.CurrentDepthBuffer = &currentRenderContext.BackBuffer->DepthBuffer;

	currentRenderContext.ViewportX = 0;
	currentRenderContext.ViewportY = 0;
	currentRenderContext.ViewportWidth = p_width;
	currentRenderContext.ViewportHeight = p_height;

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	tileRasterizerInstance.Resize(p_width, p_height);
#endif
}

void ObsidianGL::Shutdown()
{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	tileRasterizerInstance.Destroy();

	for (WorkerBin* bin : workerBins)
	{
		delete bin;
	}

	workerBins.clear();
	currentBin = nullptr;
#endif

	delete currentRenderContext.BackBuffer;
	delete currentRenderContext.FrontBuffer;

	currentRenderContext.BackBuffer = nullptr;
	currentRenderContext.FrontBuffer = nullptr;
	currentRenderContext.CurrentColorBuffer = nullptr;
	currentRenderContext.CurrentDepthBuffer = nullptr;
}

void ObsidianGL::Submit(const CommandBuffer& p_commandBuffer)
{

	static std::vector<const DrawCommand*> drawBatch;
	drawBatch.clear();

	for (const auto& record : p_commandBuffer.GetCommands())
	{
		switch (record.Type)
		{
		case ECommandType::SET_CLEAR_COLOR:
			InternalSetClearColor(record.ClearR, record.ClearG, record.ClearB, record.ClearA);
			break;

		case ECommandType::CLEAR:
			InternalClear(record.ClearFlags);
			break;

		case ECommandType::DRAW_BUFFER:
		case ECommandType::DRAW_INDEXED:
			drawBatch.push_back(&record.Command);
			break;
		}
	}

	FlushDrawBatch(drawBatch);
}

void ObsidianGL::Present()
{

	InternalSwapBuffers();
}

uint32_t ObsidianGL::CreateBuffer()
{
	return bufferPool.Create();
}

void ObsidianGL::DeleteBuffer(uint32_t p_buffer)
{
	bufferPool.Delete(p_buffer);
}

void ObsidianGL::SetBufferData(uint32_t p_buffer, const void* p_data, uint32_t p_sizeInBytes)
{
	BufferObject* buffer = bufferPool.Get(p_buffer);

	if (buffer && p_data && p_sizeInBytes > 0)
	{
		buffer->SetData(p_data, p_sizeInBytes);
	}
}

ObsidianGL::BufferObject* ObsidianGL::GetBuffer(uint32_t p_buffer)
{
	return bufferPool.Get(p_buffer);
}

void ObsidianGL::BindUniformBufferBase(uint32_t p_bindingPoint, uint32_t p_buffer)
{
	if (p_bindingPoint < MAX_UNIFORM_BINDINGS)
	{
		uniformBufferBindings[p_bindingPoint] = p_buffer;
	}
}

bool ObsidianGL::GetUBOData(uint32_t p_bindingPoint, size_t p_offset, size_t p_size, void* p_data)
{
	if (p_bindingPoint >= MAX_UNIFORM_BINDINGS || !p_data)
	{
		return false;
	}

	BufferObject* buffer = bufferPool.Get(uniformBufferBindings[p_bindingPoint]);

	if (!buffer || !buffer->Data || p_offset + p_size > buffer->Size)
	{
		return false;
	}

	std::memcpy(p_data, buffer->Data + p_offset, p_size);

	return true;
}

void ObsidianGL::BindShaderStorageBufferBase(uint32_t p_bindingPoint, uint32_t p_buffer)
{
	if (p_bindingPoint < MAX_SHADER_STORAGE_BINDINGS)
	{
		shaderStorageBufferBindings[p_bindingPoint] = p_buffer;
	}
}

bool ObsidianGL::GetSSBOData(uint32_t p_bindingPoint, size_t p_offset, size_t p_size, void* p_data)
{
	if (p_bindingPoint >= MAX_SHADER_STORAGE_BINDINGS || !p_data)
	{
		return false;
	}

	BufferObject* buffer = bufferPool.Get(shaderStorageBufferBindings[p_bindingPoint]);

	if (!buffer || !buffer->Data || p_offset + p_size > buffer->Size)
	{
		return false;
	}

	std::memcpy(p_data, buffer->Data + p_offset, p_size);

	return true;
}

size_t ObsidianGL::GetSSBOSize(uint32_t p_bindingPoint)
{
	if (p_bindingPoint >= MAX_SHADER_STORAGE_BINDINGS)
	{
		return 0;
	}

	BufferObject* buffer = bufferPool.Get(shaderStorageBufferBindings[p_bindingPoint]);

	return buffer ? buffer->Size : 0;
}

uint32_t ObsidianGL::CreateTexture()
{
	return textureManager.Generate();
}

void ObsidianGL::SetTextureData(uint32_t p_texture, uint32_t p_width, uint32_t p_height, uint16_t p_format, const void* p_data)
{
	Graphics::Texture* texture = textureManager.Get(p_texture);

	if (texture != nullptr && p_data)
	{
		texture->Upload(p_width, p_height, p_format, static_cast<const uint8_t*>(p_data));
	}
}

void ObsidianGL::SetTextureFaceData(uint32_t p_texture, uint32_t p_face, uint32_t p_width, uint32_t p_height, uint16_t p_format, const void* p_data)
{
	Graphics::Texture* texture = textureManager.Get(p_texture);

	if (texture != nullptr && p_data)
	{
		texture->UploadFace(p_face, p_width, p_height, p_format, static_cast<const uint8_t*>(p_data));
	}
}

void ObsidianGL::SetTextureParameter(uint32_t p_texture, uint16_t p_param, uint16_t p_value)
{
	Graphics::Texture* texture = textureManager.Get(p_texture);

	if (!texture)
	{
		return;
	}

	switch (p_param)
	{
	case OGL_TEXTURE_MAG_FILTER: texture->MagFilter = p_value; break;
	case OGL_TEXTURE_MIN_FILTER: texture->MinFilter = p_value; break;
	case OGL_TEXTURE_WRAP_S: texture->WrapS = p_value; break;
	case OGL_TEXTURE_WRAP_T: texture->WrapT = p_value; break;
	}
}

ObsidianGL::Shading::Sampler2D ObsidianGL::MakeSampler2D(uint32_t p_texture)
{
	ObsidianGL::Shading::Sampler2D sampler;

	if (p_texture != 0)
	{
		const ObsidianGL::Graphics::Texture* texture = textureManager.Get(p_texture);

		sampler.Texture = (texture && texture->Data) ? texture : nullptr;
	}

	return sampler;
}

ObsidianGL::Shading::SamplerCube ObsidianGL::MakeSamplerCube(uint32_t p_texture)
{
	ObsidianGL::Shading::SamplerCube sampler;

	if (p_texture != 0)
	{
		const ObsidianGL::Graphics::Texture* texture = textureManager.Get(p_texture);

		sampler.Texture = (texture && texture->FaceData[0]) ? texture : nullptr;
	}

	return sampler;
}

uint32_t ObsidianGL::CreateRenderTarget(uint32_t p_width, uint32_t p_height)
{
	uint32_t id = renderTargetPool.Create();

	RenderTarget* renderTarget = renderTargetPool.Get(id);

	if (renderTarget != nullptr)
	{
		renderTarget->Initialize(p_width, p_height);
	}

	return id;
}

void ObsidianGL::DeleteRenderTarget(uint32_t p_renderTarget)
{
	renderTargetPool.Delete(p_renderTarget);
}

void ObsidianGL::ResizeRenderTarget(uint32_t p_renderTarget, uint32_t p_width, uint32_t p_height)
{
	RenderTarget* renderTarget = renderTargetPool.Get(p_renderTarget);

	if (renderTarget)
	{
		renderTarget->Resize(p_width, p_height);
	}
}

void ObsidianGL::ClearTarget(uint32_t p_renderTarget, uint8_t p_flags)
{
	if (p_renderTarget == 0)
	{
		InternalClear(p_flags);

		return;
	}

	RenderTarget* renderTarget = renderTargetPool.Get(p_renderTarget);

	if (!renderTarget)
	{
		return;
	}

	if ((p_flags & OGL_COLOR_BUFFER_BIT) && renderTarget->ColorBuffer)
	{
		renderTarget->ColorBuffer->Clear();
	}

	if ((p_flags & OGL_DEPTH_BUFFER_BIT) && renderTarget->DepthBuffer)
	{
		renderTarget->DepthBuffer->Clear();
	}
}

void ObsidianGL::SetRenderTargetColorTexture(uint32_t p_renderTarget, uint32_t p_texture)
{
	RenderTarget* renderTarget = renderTargetPool.Get(p_renderTarget);

	if (!renderTarget || !renderTarget->ColorBuffer)
	{
		return;
	}

	renderTarget->ColorTextureId = p_texture;

	if (p_texture > 0)
	{
		Graphics::Texture* texture = textureManager.Get(p_texture);

		if (texture)
		{
			if (texture->Width != renderTarget->Width || texture->Height != renderTarget->Height || texture->Data == nullptr)
			{
				if (texture->Data)
				{
					Utils::Memory::AlignedFree(texture->Data);
				}

				texture->Width = renderTarget->Width;
				texture->Height = renderTarget->Height;
				texture->IsWidthPow2 = (renderTarget->Width & (renderTarget->Width - 1)) == 0 && renderTarget->Width > 0;
				texture->IsHeightPow2 = (renderTarget->Height & (renderTarget->Height - 1)) == 0 && renderTarget->Height > 0;
				texture->WidthMask = static_cast<int32_t>(renderTarget->Width - 1);
				texture->HeightMask = static_cast<int32_t>(renderTarget->Height - 1);
				texture->Data = static_cast<uint32_t*>(Utils::Memory::AlignedAlloc(renderTarget->Width * renderTarget->Height * sizeof(uint32_t), 32));
			}

			std::memcpy(texture->Data, renderTarget->ColorBuffer->Data, renderTarget->Width * renderTarget->Height * sizeof(uint32_t));
		}
	}
}

void ObsidianGL::SetRenderTargetDepthTexture(uint32_t p_renderTarget, uint32_t p_texture)
{
	RenderTarget* renderTarget = renderTargetPool.Get(p_renderTarget);

	if (!renderTarget || !renderTarget->DepthBuffer)
	{
		return;
	}

	renderTarget->DepthTextureId = p_texture;

	if (p_texture > 0)
	{
		Graphics::Texture* texture = textureManager.Get(p_texture);

		if (texture)
		{
			if (texture->Width != renderTarget->Width || texture->Height != renderTarget->Height || texture->Data == nullptr)
			{
				if (texture->Data)
				{
					Utils::Memory::AlignedFree(texture->Data);
				}

				texture->Width = renderTarget->Width;
				texture->Height = renderTarget->Height;
				texture->IsWidthPow2 = (renderTarget->Width & (renderTarget->Width - 1)) == 0 && renderTarget->Width > 0;
				texture->IsHeightPow2 = (renderTarget->Height & (renderTarget->Height - 1)) == 0 && renderTarget->Height > 0;
				texture->WidthMask = static_cast<int32_t>(renderTarget->Width - 1);
				texture->HeightMask = static_cast<int32_t>(renderTarget->Height - 1);
				texture->Data = static_cast<uint32_t*>(Utils::Memory::AlignedAlloc(renderTarget->Width * renderTarget->Height * sizeof(uint32_t), 32));
			}

			const Depth* depthData = renderTarget->DepthBuffer->Data;

			for (uint32_t i = 0; i < renderTarget->Width * renderTarget->Height; ++i)
			{
				float d = std::min(1.0f, std::max(0.0f, depthData[i]));
				uint8_t encoded = static_cast<uint8_t>(d * 255.0f);

				texture->Data[i] = (static_cast<uint32_t>(encoded) << 24) |
					(static_cast<uint32_t>(encoded) << 16) |
					(static_cast<uint32_t>(encoded) << 8) | 0xFF;
			}
		}
	}
}

void ObsidianGL::ReadPixels(uint32_t p_renderTarget, int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height, void* p_outData)
{
	if (!p_outData)
	{
		return;
	}

	Buffers::ColorBuffer* color = nullptr;

	if (p_renderTarget == 0)
	{
		color = currentRenderContext.CurrentColorBuffer;
	}
	else
	{
		RenderTarget* renderTarget = renderTargetPool.Get(p_renderTarget);

		if (renderTarget)
		{
			color = renderTarget->ColorBuffer;
		}
	}

	if (!color)
	{
		return;
	}

	uint32_t* out = static_cast<uint32_t*>(p_outData);

	for (uint32_t row = 0; row < p_height; ++row)
	{
		const int32_t sy = p_y + static_cast<int32_t>(row);

		if (sy < 0 || sy >= static_cast<int32_t>(color->Height))
		{
			continue;
		}

		const RGBA8* sourceRow = color->GetRow(static_cast<uint32_t>(sy));

		for (uint32_t col = 0; col < p_width; ++col)
		{
			const int32_t sx = p_x + static_cast<int32_t>(col);

			if (sx < 0 || sx >= static_cast<int32_t>(color->Width))
			{
				out[row * p_width + col] = 0;
				continue;
			}

			out[row * p_width + col] = sourceRow[sx];
		}
	}
}

void ObsidianGL::Blit(uint32_t p_source, uint32_t p_destination, int32_t p_sourceX0, int32_t p_sourceY0, int32_t p_sourceX1, int32_t p_sourceY1, int32_t p_destinationX0, int32_t p_destinationY0, int32_t p_destinationX1, int32_t p_destinationY1, uint8_t p_mask)
{
	Buffers::ColorBuffer* sourceColor = nullptr;
	Buffers::DepthBuffer* sourceDepth = nullptr;

	if (p_source == 0)
	{
		sourceColor = currentRenderContext.CurrentColorBuffer;
		sourceDepth = currentRenderContext.CurrentDepthBuffer;
	}
	else
	{
		RenderTarget* renderTarget = renderTargetPool.Get(p_source);

		if (renderTarget)
		{
			sourceColor = renderTarget->ColorBuffer;
			sourceDepth = renderTarget->DepthBuffer;
		}
	}

	Buffers::ColorBuffer* destinationColor = nullptr;
	Buffers::DepthBuffer* destinationDepth = nullptr;

	if (p_destination == 0)
	{
		destinationColor = currentRenderContext.CurrentColorBuffer;
		destinationDepth = currentRenderContext.CurrentDepthBuffer;
	}
	else
	{
		RenderTarget* renderTarget = renderTargetPool.Get(p_destination);

		if (renderTarget)
		{
			destinationColor = renderTarget->ColorBuffer;
			destinationDepth = renderTarget->DepthBuffer;
		}
	}

	if ((p_mask & OGL_COLOR_BUFFER_BIT) && sourceColor && destinationColor)
	{
		const int32_t sourceWidth = p_sourceX1 - p_sourceX0;
		const int32_t sourceHeight = p_sourceY1 - p_sourceY0;
		const int32_t destinationWidth = p_destinationX1 - p_destinationX0;
		const int32_t destinationHeight = p_destinationY1 - p_destinationY0;
		const int32_t copyWidth = std::min(sourceWidth, destinationWidth);
		const int32_t copyHeight = std::min(sourceHeight, destinationHeight);

		for (int32_t y = 0; y < copyHeight; ++y)
		{
			const int32_t sy = p_sourceY0 + y;
			const int32_t dy = p_destinationY0 + y;

			if (sy < 0 || sy >= static_cast<int32_t>(sourceColor->Height))
			{
				continue;
			}

			if (dy < 0 || dy >= static_cast<int32_t>(destinationColor->Height))
			{
				continue;
			}

			const RGBA8* sourceRow = sourceColor->GetRow(static_cast<uint32_t>(sy));
			RGBA8* destinationRow = destinationColor->GetRow(static_cast<uint32_t>(dy));

			for (int32_t x = 0; x < copyWidth; ++x)
			{
				const int32_t sx = p_sourceX0 + x;
				const int32_t dx = p_destinationX0 + x;

				if (sx < 0 || sx >= static_cast<int32_t>(sourceColor->Width))
				{
					continue;
				}

				if (dx < 0 || dx >= static_cast<int32_t>(destinationColor->Width))
				{
					continue;
				}

				destinationRow[dx] = sourceRow[sx];
			}
		}
	}

	if ((p_mask & OGL_DEPTH_BUFFER_BIT) && sourceDepth && destinationDepth)
	{
		const int32_t copyWidth = std::min(p_sourceX1 - p_sourceX0, p_destinationX1 - p_destinationX0);
		const int32_t copyHeight = std::min(p_sourceY1 - p_sourceY0, p_destinationY1 - p_destinationY0);

		for (int32_t y = 0; y < copyHeight; ++y)
		{
			const int32_t sy = p_sourceY0 + y;
			const int32_t dy = p_destinationY0 + y;

			if (sy < 0 || sy >= static_cast<int32_t>(sourceDepth->Height))
			{
				continue;
			}

			if (dy < 0 || dy >= static_cast<int32_t>(destinationDepth->Height))
			{
				continue;
			}

			const Depth* sourceRow = sourceDepth->GetRow(static_cast<uint32_t>(sy));
			Depth* destinationRow = destinationDepth->GetRow(static_cast<uint32_t>(dy));

			for (int32_t x = 0; x < copyWidth; ++x)
			{
				const int32_t sx = p_sourceX0 + x;
				const int32_t dx = p_destinationX0 + x;

				if (sx < 0 || sx >= static_cast<int32_t>(sourceDepth->Width))
				{
					continue;
				}

				if (dx < 0 || dx >= static_cast<int32_t>(destinationDepth->Width))
				{
					continue;
				}

				destinationRow[dx] = sourceRow[sx];
			}
		}
	}
}

void ObsidianGL::DeleteTexture(uint32_t p_texture)
{
	textureManager.Delete(p_texture);
}

uint32_t* ObsidianGL::GetFrameBufferData()
{
	auto* front = currentRenderContext.FrontBuffer;

	return front ? front->ColorBuffer.Data : nullptr;
}

uint32_t ObsidianGL::GetFrameBufferPitch()
{
	auto* front = currentRenderContext.FrontBuffer;

	return front ? front->ColorBuffer.Width * sizeof(uint32_t) : 0;
}

uint32_t ObsidianGL::GetFrameBufferWidth()
{
	auto* front = currentRenderContext.FrontBuffer;

	return front ? front->ColorBuffer.Width : 0;
}

uint32_t ObsidianGL::GetFrameBufferHeight()
{
	auto* front = currentRenderContext.FrontBuffer;

	return front ? front->ColorBuffer.Height : 0;
}
