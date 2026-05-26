#include "ObsidianGL/ObsidianGL.h"

#include <algorithm>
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
#include "ObsidianGL/Programs/Program.h"
#include "ObsidianGL/RenderTarget.h"
#include "ObsidianGL/ResourcePool.h"
#include "ObsidianGL/PipelineVertex.h"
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

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	thread_local bool tileClipActive = false;
	thread_local int32_t tileClipMinX = 0;
	thread_local int32_t tileClipMinY = 0;
	thread_local int32_t tileClipMaxX = 0;
	thread_local int32_t tileClipMaxY = 0;

	thread_local const ObsidianGL::Graphics::Texture* tileTextureOverride = nullptr;
	thread_local bool tileDepthTestOverride = false;
	thread_local bool tileDepthWriteOverride = false;
	thread_local bool tileBlendOverride = false;
	thread_local uint16_t tileBlendSourceOverride = OGL_ONE;
	thread_local uint16_t tileBlendDestinationOverride = OGL_ZERO;
	thread_local bool tileColorMaskROverride = true;
	thread_local bool tileColorMaskGOverride = true;
	thread_local bool tileColorMaskBOverride = true;
	thread_local bool tileColorMaskAOverride = true;

	thread_local ObsidianGL::Programs::Program* tileProgramOverride = nullptr;
	thread_local const ObsidianGL::UniformBlock* tileUniformsOverride = nullptr;
	thread_local ObsidianGL::Programs::VaryingStorage tileVaryingsOverride;
	thread_local const ObsidianGL::Graphics::Texture* const* tileResolvedTexturesOverride = nullptr;
	thread_local uint8_t tileResolvedTextureCountOverride = 0;

	thread_local bool tileCullEnabledOverride = true;
	thread_local uint16_t tileCullFaceOverride = OGL_BACK;
	thread_local uint16_t tileFrontFaceOverride = OGL_CCW;
	thread_local uint16_t tileDepthFuncOverride = OGL_LESS;
	thread_local bool tileAlphaTestEnabledOverride = false;
	thread_local uint16_t tileAlphaFuncOverride = OGL_ALWAYS;
	thread_local float tileAlphaRefOverride = 0.0f;

#define OBSIDIAN_TILE_CLIP_MIN_X (tileClipActive ? tileClipMinX : 0)
#define OBSIDIAN_TILE_CLIP_MIN_Y (tileClipActive ? tileClipMinY : 0)
#define OBSIDIAN_TILE_CLIP_MAX_X (tileClipActive ? tileClipMaxX : static_cast<int32_t>(width - 1))
#define OBSIDIAN_TILE_CLIP_MAX_Y (tileClipActive ? tileClipMaxY : static_cast<int32_t>(height - 1))
#else
#define OBSIDIAN_TILE_CLIP_MIN_X 0
#define OBSIDIAN_TILE_CLIP_MIN_Y 0
#define OBSIDIAN_TILE_CLIP_MAX_X static_cast<int32_t>(width - 1)
#define OBSIDIAN_TILE_CLIP_MAX_Y static_cast<int32_t>(height - 1)
#endif

	ObsidianGL::Programs::Program* currentProgram = nullptr;
	const ObsidianGL::UniformBlock* currentUniforms = nullptr;
	ObsidianGL::Programs::VaryingStorage currentVaryings;
	const ObsidianGL::Graphics::Texture* const* currentResolvedTextures = nullptr;
	uint8_t currentResolvedTextureCount = 0;

	RenderContext currentRenderContext;

	ObsidianGL::Managers::TextureManager textureManager;

	ObsidianGL::ResourcePool<ObsidianGL::BufferObject> bufferPool;
	ObsidianGL::ResourcePool<ObsidianGL::RenderTarget> renderTargetPool;

	ObsidianGL::Rasterization::Tiling::TileRasterizer tileRasterizerInstance;

	ObsidianGL::Programs::Program* GetActiveProgram()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileProgramOverride;
		}
#endif
		return currentProgram;
	}

	const ObsidianGL::UniformBlock* GetActiveUniforms()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileUniformsOverride;
		}
#endif
		return currentUniforms;
	}

	ObsidianGL::Programs::VaryingStorage& GetActiveVaryings()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileVaryingsOverride;
		}
#endif
		return currentVaryings;
	}

	const ObsidianGL::Graphics::Texture* const* GetActiveResolvedTextures()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileResolvedTexturesOverride;
		}
#endif
		return currentResolvedTextures;
	}

	uint8_t GetActiveResolvedTextureCount()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileResolvedTextureCountOverride;
		}
#endif
		return currentResolvedTextureCount;
	}

	const ObsidianGL::Graphics::Texture* GetActiveTexture()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileTextureOverride;
		}
#endif

		if (currentRenderContext.BoundTextureId == 0)
		{
			return nullptr;
		}

		const ObsidianGL::Graphics::Texture* texture = textureManager.Get(currentRenderContext.BoundTextureId);

		return (texture && texture->Data) ? texture : nullptr;
	}

	bool IsDepthTestActive()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileDepthTestOverride;
		}
#endif
		return (currentRenderContext.State & OGL_DEPTH_TEST) && currentRenderContext.CurrentDepthBuffer;
	}

	bool IsDepthWriteActive()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileDepthWriteOverride;
		}
#endif
		return (currentRenderContext.State & OGL_DEPTH_WRITE) && currentRenderContext.CurrentDepthBuffer;
	}

	bool IsBlendActive()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileBlendOverride;
		}
#endif
		return (currentRenderContext.State & OGL_BLEND) != 0;
	}

	uint16_t GetBlendSourceFactor()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileBlendSourceOverride;
		}
#endif
		return currentRenderContext.BlendSource;
	}

	uint16_t GetBlendDestinationFactor()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileBlendDestinationOverride;
		}
#endif
		return currentRenderContext.BlendDestination;
	}

	struct ColorMask
	{
		bool R;
		bool G;
		bool B;
		bool A;
	};

	ColorMask GetColorMask()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return { .R = tileColorMaskROverride, .G = tileColorMaskGOverride, .B = tileColorMaskBOverride, .A = tileColorMaskAOverride };
		}
#endif
		return { .R = currentRenderContext.ColorMaskR, .G = currentRenderContext.ColorMaskG, .B = currentRenderContext.ColorMaskB, .A = currentRenderContext.ColorMaskA };
	}

	bool IsCullFaceActive()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileCullEnabledOverride;
		}
#endif
		return (currentRenderContext.State & OGL_CULL_FACE) != 0;
	}

	uint16_t GetCullFace()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileCullFaceOverride;
		}
#endif
		return currentRenderContext.CullFace;
	}

	uint16_t GetFrontFace()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileFrontFaceOverride;
		}
#endif
		return currentRenderContext.FrontFace;
	}

	uint16_t GetDepthFunc()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileDepthFuncOverride;
		}
#endif
		return currentRenderContext.DepthFunc;
	}

	bool IsAlphaTestActive()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileAlphaTestEnabledOverride;
		}
#endif
		return (currentRenderContext.State & OGL_ALPHA_TEST) != 0;
	}

	uint16_t GetAlphaFunc()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileAlphaFuncOverride;
		}
#endif
		return currentRenderContext.AlphaFunc;
	}

	float GetAlphaRef()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileClipActive)
		{
			return tileAlphaRefOverride;
		}
#endif
		return currentRenderContext.AlphaRef;
	}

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

	inline bool AlphaTestPasses(float p_alpha)
	{
		if (!IsAlphaTestActive())
		{
			return true;
		}

		const float alphaReference = GetAlphaRef();

		switch (GetAlphaFunc())
		{
		case OGL_NEVER: return false;
		case OGL_LESS: return p_alpha < alphaReference;
		case OGL_EQUAL: return p_alpha == alphaReference;
		case OGL_LEQUAL: return p_alpha <= alphaReference;
		case OGL_GREATER: return p_alpha > alphaReference;
		case OGL_NOTEQUAL: return p_alpha != alphaReference;
		case OGL_GEQUAL: return p_alpha >= alphaReference;
		case OGL_ALWAYS: return true;
		default: return true;
		}
	}

	inline bool DepthPassesScalar(float fragDepth, float storedDepth)
	{
		switch (GetDepthFunc())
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
	inline __m256 DepthPassesAVX2(const __m256& fragDepth, const __m256& storedDepth)
	{
		switch (GetDepthFunc())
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
#endif

#ifdef __SSE2__
	inline __m128 DepthPassesSSE(const __m128& fragDepth, const __m128& storedDepth)
	{
		switch (GetDepthFunc())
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
#endif

	void RasterizeTriangle3D_Scalar(const glm::vec4& p_vertex0, const glm::vec4& p_vertex1, const glm::vec4& p_vertex2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const uint32_t width = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t height = currentRenderContext.CurrentColorBuffer->Height;

		const float invW0 = 1.0f / p_vertex0.w;
		float invW1 = 1.0f / p_vertex1.w;
		float invW2 = 1.0f / p_vertex2.w;

		const glm::vec3 ndc0 = glm::vec3(p_vertex0) * invW0;
		glm::vec3 ndc1 = glm::vec3(p_vertex1) * invW1;
		glm::vec3 ndc2 = glm::vec3(p_vertex2) * invW2;

		const glm::vec2 screen0(NdcToScreenX(ndc0.x), NdcToScreenY(ndc0.y));
		glm::vec2 screen1(NdcToScreenX(ndc1.x), NdcToScreenY(ndc1.y));
		glm::vec2 screen2(NdcToScreenX(ndc2.x), NdcToScreenY(ndc2.y));

		const float area = (screen1.x - screen0.x) * (screen2.y - screen0.y) - (screen1.y - screen0.y) * (screen2.x - screen0.x);

		if (std::abs(area) < 0.5f)
		{
			return;
		}

		if (IsCullFaceActive())
		{
			const bool isFrontFacing = (GetFrontFace() == OGL_CCW) ? (area < 0.0f) : (area > 0.0f);

			if ((GetCullFace() == OGL_BACK && !isFrontFacing) || (GetCullFace() == OGL_FRONT && isFrontFacing))
			{
				return;
			}
		}

		const bool swapWinding = (area < 0.0f);

		if (swapWinding)
		{
			std::swap(screen1, screen2);
			std::swap(ndc1, ndc2);
			std::swap(invW1, invW2);
		}

		const auto& color1 = swapWinding ? p_color2 : p_color1;
		const auto& color2 = swapWinding ? p_color1 : p_color2;
		const auto& textureCoordinate1 = swapWinding ? p_textureCoordinate2 : p_textureCoordinate1;
		const auto& textureCoordinate2 = swapWinding ? p_textureCoordinate1 : p_textureCoordinate2;

		ObsidianGL::Geometry::Triangle triangle(screen0, screen1, screen2);

		if (triangle.InvFixedDoubledArea == 0.0f)
		{
			return;
		}

		const int32_t minX = std::max(triangle.BoundingBox.MinX, OBSIDIAN_TILE_CLIP_MIN_X);
		const int32_t minY = std::max(triangle.BoundingBox.MinY, OBSIDIAN_TILE_CLIP_MIN_Y);
		const int32_t maxX = std::min(triangle.BoundingBox.MaxX, OBSIDIAN_TILE_CLIP_MAX_X);
		const int32_t maxY = std::min(triangle.BoundingBox.MaxY, OBSIDIAN_TILE_CLIP_MAX_Y);

		if (maxX < minX || maxY < minY)
		{
			return;
		}

		const float depth0 = ndc0.z * 0.5f + 0.5f;
		const float depth1 = ndc1.z * 0.5f + 0.5f;
		const float depth2 = ndc2.z * 0.5f + 0.5f;

		const glm::vec4 color0OverW = p_color0 * invW0;
		const glm::vec4 color1OverW = color1 * invW1;
		const glm::vec4 color2OverW = color2 * invW2;

		const glm::vec2 texCoord0OverW = p_textureCoordinate0 * invW0;
		const glm::vec2 texCoord1OverW = textureCoordinate1 * invW1;
		const glm::vec2 texCoord2OverW = textureCoordinate2 * invW2;

		const bool depthTest = IsDepthTestActive();
		const bool depthWrite = IsDepthWriteActive();

		const ObsidianGL::Graphics::Texture* texture = GetActiveTexture();

		const bool blendActive = IsBlendActive();
		const uint16_t blendSource = GetBlendSourceFactor();
		const uint16_t blendDestination = GetBlendDestinationFactor();
		const ColorMask colorMask = GetColorMask();
		const bool alphaTestActive = IsAlphaTestActive();
		const bool needsPerPixelWrite = blendActive || alphaTestActive || !colorMask.R || !colorMask.G || !colorMask.B || !colorMask.A;

		ObsidianGL::Programs::Program* program = GetActiveProgram();
		const ObsidianGL::UniformBlock* uniforms = program ? GetActiveUniforms() : nullptr;
		ObsidianGL::Programs::VaryingStorage* varyings = program ? &GetActiveVaryings() : nullptr;
		const uint8_t varyingCount = program ? program->GetVaryingCount() : 0;

		glm::vec4 varying0OverW[OGL_MAX_VARYING_SLOTS], varying1OverW[OGL_MAX_VARYING_SLOTS], varying2OverW[OGL_MAX_VARYING_SLOTS];

		if (program && varyings)
		{
			const uint8_t idx1 = swapWinding ? 2 : 1;
			const uint8_t idx2 = swapWinding ? 1 : 2;

			for (uint8_t s = 0; s < varyingCount; ++s)
			{
				varying0OverW[s] = varyings->VertexData[0][s] * invW0;
				varying1OverW[s] = varyings->VertexData[idx1][s] * invW1;
				varying2OverW[s] = varyings->VertexData[idx2][s] * invW2;
			}
		}

		ObsidianGL::Programs::ShaderContext fragmentContext;

		if (program && varyings)
		{
			fragmentContext.Varyings = varyings;
			fragmentContext.Textures = GetActiveResolvedTextures();
			fragmentContext.TextureCount = GetActiveResolvedTextureCount();
		}

		for (int32_t y = minY; y <= maxY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			for (int32_t x = minX; x <= maxX; ++x)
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

				if (depthTest && depthRow)
				{
					if (!DepthPassesScalar(depth, depthRow[x]))
					{
						continue;
					}
				}

				glm::vec4 color;

				if (program && varyings && uniforms)
				{
					for (uint8_t s = 0; s < varyingCount; ++s)
					{
						varyings->Interpolated[s] = (w * varying0OverW[s] + u * varying1OverW[s] + v * varying2OverW[s]) * correctedW;
					}

					color = program->FragmentShader(*uniforms, fragmentContext);

					if (color.a < 0.0f)
					{
						continue;
					}
				}
				else
				{
					const glm::vec4 colorInterpolated = w * color0OverW + u * color1OverW + v * color2OverW;

					color = colorInterpolated * correctedW;

					if (texture)
					{
						const glm::vec2 textureInterpolated = w * texCoord0OverW + u * texCoord1OverW + v * texCoord2OverW;
						const glm::vec2 textureCoordinate = textureInterpolated * correctedW;

						uint32_t texel = texture->Sample(textureCoordinate.x, textureCoordinate.y);

						float r;
						float g;
						float b;
						float a;

						ObsidianGL::Graphics::UnpackColorToFloat(texel, r, g, b, a);

						color.r *= r;
						color.g *= g;
						color.b *= b;
						color.a *= a;
					}
				}

				if (!AlphaTestPasses(color.a))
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
	void RasterizeTriangle3D_AVX2(const glm::vec4& p_vertex0, const glm::vec4& p_vertex1, const glm::vec4& p_vertex2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const uint32_t width = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t height = currentRenderContext.CurrentColorBuffer->Height;

		const float invW0 = 1.0f / p_vertex0.w;
		float invW1 = 1.0f / p_vertex1.w;
		float invW2 = 1.0f / p_vertex2.w;

		const glm::vec3 ndc0 = glm::vec3(p_vertex0) * invW0;
		glm::vec3 ndc1 = glm::vec3(p_vertex1) * invW1;
		glm::vec3 ndc2 = glm::vec3(p_vertex2) * invW2;

		const glm::vec2 screen0(NdcToScreenX(ndc0.x), NdcToScreenY(ndc0.y));
		glm::vec2 screen1(NdcToScreenX(ndc1.x), NdcToScreenY(ndc1.y));
		glm::vec2 screen2(NdcToScreenX(ndc2.x), NdcToScreenY(ndc2.y));

		const float area = (screen1.x - screen0.x) * (screen2.y - screen0.y) - (screen1.y - screen0.y) * (screen2.x - screen0.x);

		if (std::abs(area) < 0.5f)
		{
			return;
		}

		if (IsCullFaceActive())
		{
			const bool isFrontFacing = (GetFrontFace() == OGL_CCW) ? (area < 0.0f) : (area > 0.0f);

			if ((GetCullFace() == OGL_BACK && !isFrontFacing) || (GetCullFace() == OGL_FRONT && isFrontFacing))
			{
				return;
			}
		}

		const bool swapWinding = (area < 0.0f);

		if (swapWinding)
		{
			std::swap(screen1, screen2);
			std::swap(ndc1, ndc2);
			std::swap(invW1, invW2);
		}

		const auto& color1 = swapWinding ? p_color2 : p_color1;
		const auto& color2 = swapWinding ? p_color1 : p_color2;

		const auto& textureCoordinate1 = swapWinding ? p_textureCoordinate2 : p_textureCoordinate1;
		const auto& textureCoordinate2 = swapWinding ? p_textureCoordinate1 : p_textureCoordinate2;

		ObsidianGL::Geometry::Triangle triangle(screen0, screen1, screen2);

		if (triangle.InvFixedDoubledArea == 0.0f)
		{
			return;
		}

		const int32_t minX = std::max(triangle.BoundingBox.MinX, OBSIDIAN_TILE_CLIP_MIN_X);
		const int32_t minY = std::max(triangle.BoundingBox.MinY, OBSIDIAN_TILE_CLIP_MIN_Y);
		const int32_t maxX = std::min(triangle.BoundingBox.MaxX, OBSIDIAN_TILE_CLIP_MAX_X);
		const int32_t maxY = std::min(triangle.BoundingBox.MaxY, OBSIDIAN_TILE_CLIP_MAX_Y);

		if (maxX < minX || maxY < minY)
		{
			return;
		}

		const float depth0 = ndc0.z * 0.5f + 0.5f;
		const float depth1 = ndc1.z * 0.5f + 0.5f;
		const float depth2 = ndc2.z * 0.5f + 0.5f;

		const glm::vec4 color0OverW = p_color0 * invW0;
		const glm::vec4 color1OverW = color1 * invW1;
		const glm::vec4 color2OverW = color2 * invW2;

		const glm::vec2 texCoord0OverW = p_textureCoordinate0 * invW0;
		const glm::vec2 texCoord1OverW = textureCoordinate1 * invW1;
		const glm::vec2 texCoord2OverW = textureCoordinate2 * invW2;

		const bool depthTest = IsDepthTestActive();
		const bool depthWrite = IsDepthWriteActive();

		const ObsidianGL::Graphics::Texture* texture = GetActiveTexture();

		const bool blendActive = IsBlendActive();
		const uint16_t blendSource = GetBlendSourceFactor();
		const uint16_t blendDestination = GetBlendDestinationFactor();
		const ColorMask colorMask = GetColorMask();
		const bool alphaTestActive = IsAlphaTestActive();
		const bool needsPerPixelWrite = blendActive || alphaTestActive || !colorMask.R || !colorMask.G || !colorMask.B || !colorMask.A;

		const __m256 inverseW0 = _mm256_set1_ps(invW0);
		const __m256 inverseW1 = _mm256_set1_ps(invW1);
		const __m256 inverseW2 = _mm256_set1_ps(invW2);
		const __m256 zeros = _mm256_setzero_ps();
		const __m256 ones = _mm256_set1_ps(1.0f);

		const auto baryConst = triangle.PrepareSIMDBarycentricSetup8();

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

				__m256 oneOverW = _mm256_add_ps(_mm256_add_ps(_mm256_mul_ps(weightW, inverseW0), _mm256_mul_ps(weightU, inverseW1)), _mm256_mul_ps(weightV, inverseW2));
				__m256 perspectiveW = _mm256_div_ps(ones, oneOverW);

				__m256 interpolatedDepth = _mm256_add_ps(_mm256_add_ps(
					_mm256_mul_ps(weightW, _mm256_set1_ps(depth0)),
					_mm256_mul_ps(weightU, _mm256_set1_ps(depth1))),
					_mm256_mul_ps(weightV, _mm256_set1_ps(depth2)));

				__m256 depthValidMask = _mm256_and_ps(_mm256_cmp_ps(interpolatedDepth, zeros, _CMP_GE_OQ), _mm256_cmp_ps(interpolatedDepth, ones, _CMP_LE_OQ));

				insideMask = _mm256_and_ps(insideMask, depthValidMask);

				if (depthTest && depthRow)
				{
					__m256 bufferedDepth = _mm256_loadu_ps(&depthRow[x]);

					__m256 depthPassMask = DepthPassesAVX2(interpolatedDepth, bufferedDepth);

					insideMask = _mm256_and_ps(insideMask, depthPassMask);
				}

				insideBits = _mm256_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m256i sampledTexels = _mm256_setzero_si256();

				if (texture)
				{
					__m256 interpolatedU = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(texCoord0OverW.x)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(texCoord1OverW.x))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(texCoord2OverW.x))), perspectiveW);

					__m256 interpolatedV = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(texCoord0OverW.y)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(texCoord1OverW.y))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(texCoord2OverW.y))), perspectiveW);

					alignas(32) float textureU[8];
					alignas(32) float textureV[8];

					_mm256_store_ps(textureU, interpolatedU);
					_mm256_store_ps(textureV, interpolatedV);

					alignas(32) uint32_t texels[8];

					texture->SampleNearest8_AVX2(textureU, textureV, texels);
					sampledTexels = _mm256_load_si256(reinterpret_cast<const __m256i*>(texels));
				}

				if (needsPerPixelWrite)
				{
					__m256 red = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.r)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.r))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.r))), perspectiveW);

					if (texture)
						red = _mm256_mul_ps(red, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(sampledTexels, 24), _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					__m256 green = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.g)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.g))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.g))), perspectiveW);

					if (texture)
						green = _mm256_mul_ps(green, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(sampledTexels, 16), _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					__m256 blue = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.b)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.b))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.b))), perspectiveW);

					if (texture)
						blue = _mm256_mul_ps(blue, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(sampledTexels, 8), _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					__m256 alpha = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.a)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.a))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.a))), perspectiveW);

					if (texture)
						alpha = _mm256_mul_ps(alpha, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(sampledTexels, _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					red = _mm256_min_ps(_mm256_max_ps(red, zeros), ones);
					green = _mm256_min_ps(_mm256_max_ps(green, zeros), ones);
					blue = _mm256_min_ps(_mm256_max_ps(blue, zeros), ones);
					alpha = _mm256_min_ps(_mm256_max_ps(alpha, zeros), ones);

					alignas(32) float sourceR[8], sourceG[8], sourceB[8], sourceA[8], depths[8];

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

							if (!AlphaTestPasses(source.a))
							{
								continue;
							}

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
					__m256 channel = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.r)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.r))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.r))), perspectiveW);

					if (texture)
						channel = _mm256_mul_ps(channel, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(sampledTexels, 24), _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					__m256i packedColor = _mm256_slli_epi32(_mm256_cvtps_epi32(
						_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(channel, zeros), ones), _mm256_set1_ps(255.0f))), 24);

					channel = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.g)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.g))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.g))), perspectiveW);

					if (texture)
						channel = _mm256_mul_ps(channel, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(sampledTexels, 16), _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					packedColor = _mm256_or_si256(packedColor, _mm256_slli_epi32(_mm256_cvtps_epi32(
						_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(channel, zeros), ones), _mm256_set1_ps(255.0f))), 16));

					channel = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.b)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.b))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.b))), perspectiveW);

					if (texture)
						channel = _mm256_mul_ps(channel, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srli_epi32(sampledTexels, 8), _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					packedColor = _mm256_or_si256(packedColor, _mm256_slli_epi32(_mm256_cvtps_epi32(
						_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(channel, zeros), ones), _mm256_set1_ps(255.0f))), 8));

					channel = _mm256_mul_ps(_mm256_add_ps(_mm256_add_ps(
						_mm256_mul_ps(weightW, _mm256_set1_ps(color0OverW.a)),
						_mm256_mul_ps(weightU, _mm256_set1_ps(color1OverW.a))),
						_mm256_mul_ps(weightV, _mm256_set1_ps(color2OverW.a))), perspectiveW);

					if (texture)
						channel = _mm256_mul_ps(channel, _mm256_mul_ps(_mm256_cvtepi32_ps(_mm256_and_si256(sampledTexels, _mm256_set1_epi32(0xFF))), _mm256_set1_ps(1.0f / 255.0f)));

					packedColor = _mm256_or_si256(packedColor, _mm256_cvtps_epi32(
						_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(channel, zeros), ones), _mm256_set1_ps(255.0f))));

					if (insideBits == 0xFF)
					{
						_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), packedColor);

						if (depthWrite && depthRow)
						{
							_mm256_storeu_ps(&depthRow[x], interpolatedDepth);
						}
					}
					else
					{
						__m256 oldColors = _mm256_castsi256_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&colorRow[x])));
						__m256 newColors = _mm256_castsi256_ps(packedColor);
						__m256 blended = _mm256_blendv_ps(oldColors, newColors, insideMask);

						_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), _mm256_castps_si256(blended));

						if (depthWrite && depthRow)
						{
							__m256 oldDepth = _mm256_loadu_ps(&depthRow[x]);
							__m256 newDepth = _mm256_blendv_ps(oldDepth, interpolatedDepth, insideMask);

							_mm256_storeu_ps(&depthRow[x], newDepth);
						}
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

				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x]))
				{
					continue;
				}

				const glm::vec4 colorInterpolated = w * color0OverW + u * color1OverW + v * color2OverW;
				glm::vec4 color = colorInterpolated * correctedW;

				if (texture)
				{
					const glm::vec2 textureInterpolated = w * texCoord0OverW + u * texCoord1OverW + v * texCoord2OverW;
					const glm::vec2 textureCoordinate = textureInterpolated * correctedW;

					uint32_t texel = texture->Sample(textureCoordinate.x, textureCoordinate.y);

					float r;
					float g;
					float b;
					float a;

					ObsidianGL::Graphics::UnpackColorToFloat(texel, r, g, b, a);

					color.r *= r;
					color.g *= g;
					color.b *= b;
					color.a *= a;
				}

				if (!AlphaTestPasses(color.a))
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
#endif

#if defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
	void RasterizeTriangle3D_SSE(const glm::vec4& p_vertex0, const glm::vec4& p_vertex1, const glm::vec4& p_vertex2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const uint32_t width = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t height = currentRenderContext.CurrentColorBuffer->Height;

		const float invW0 = 1.0f / p_vertex0.w;
		float invW1 = 1.0f / p_vertex1.w;
		float invW2 = 1.0f / p_vertex2.w;

		const glm::vec3 ndc0 = glm::vec3(p_vertex0) * invW0;
		glm::vec3 ndc1 = glm::vec3(p_vertex1) * invW1;
		glm::vec3 ndc2 = glm::vec3(p_vertex2) * invW2;

		const glm::vec2 screen0(NdcToScreenX(ndc0.x), NdcToScreenY(ndc0.y));

		glm::vec2 screen1(NdcToScreenX(ndc1.x), NdcToScreenY(ndc1.y));
		glm::vec2 screen2(NdcToScreenX(ndc2.x), NdcToScreenY(ndc2.y));

		const float area = (screen1.x - screen0.x) * (screen2.y - screen0.y) - (screen1.y - screen0.y) * (screen2.x - screen0.x);

		if (std::abs(area) < 0.5f)
		{
			return;
		}

		if (IsCullFaceActive())
		{
			const bool isFrontFacing = (GetFrontFace() == OGL_CCW) ? (area < 0.0f) : (area > 0.0f);

			if ((GetCullFace() == OGL_BACK && !isFrontFacing) || (GetCullFace() == OGL_FRONT && isFrontFacing))
			{
				return;
			}
		}

		const bool swapWinding = (area < 0.0f);

		if (swapWinding)
		{
			std::swap(screen1, screen2);
			std::swap(ndc1, ndc2);
			std::swap(invW1, invW2);
		}

		const auto& color1 = swapWinding ? p_color2 : p_color1;
		const auto& color2 = swapWinding ? p_color1 : p_color2;
		const auto& textureCoordinate1 = swapWinding ? p_textureCoordinate2 : p_textureCoordinate1;
		const auto& textureCoordinate2 = swapWinding ? p_textureCoordinate1 : p_textureCoordinate2;

		ObsidianGL::Geometry::Triangle triangle(screen0, screen1, screen2);

		if (triangle.FixedDoubledArea == 0.0f)
		{
			return;
		}

		const int32_t minX = std::max(triangle.BoundingBox.MinX, OBSIDIAN_TILE_CLIP_MIN_X);
		const int32_t minY = std::max(triangle.BoundingBox.MinY, OBSIDIAN_TILE_CLIP_MIN_Y);
		const int32_t maxX = std::min(triangle.BoundingBox.MaxX, OBSIDIAN_TILE_CLIP_MAX_X);
		const int32_t maxY = std::min(triangle.BoundingBox.MaxY, OBSIDIAN_TILE_CLIP_MAX_Y);

		if (maxX < minX || maxY < minY)
		{
			return;
		}

		const float depth0 = ndc0.z * 0.5f + 0.5f;
		const float depth1 = ndc1.z * 0.5f + 0.5f;
		const float depth2 = ndc2.z * 0.5f + 0.5f;

		const glm::vec4 color0OverW = p_color0 * invW0;
		const glm::vec4 color1OverW = color1 * invW1;
		const glm::vec4 color2OverW = color2 * invW2;

		const glm::vec2 texCoord0OverW = p_textureCoordinate0 * invW0;
		const glm::vec2 texCoord1OverW = textureCoordinate1 * invW1;
		const glm::vec2 texCoord2OverW = textureCoordinate2 * invW2;

		const bool depthTest = IsDepthTestActive();
		const bool depthWrite = IsDepthWriteActive();

		const ObsidianGL::Graphics::Texture* texture = GetActiveTexture();

		const bool blendActive = IsBlendActive();
		const uint16_t blendSource = GetBlendSourceFactor();
		const uint16_t blendDestination = GetBlendDestinationFactor();
		const ColorMask colorMask = GetColorMask();
		const bool alphaTestActive = IsAlphaTestActive();
		const bool needsPerPixelWrite = blendActive || alphaTestActive || !colorMask.R || !colorMask.G || !colorMask.B || !colorMask.A;

		const __m128 inverseW0 = _mm_set1_ps(invW0);
		const __m128 inverseW1 = _mm_set1_ps(invW1);
		const __m128 inverseW2 = _mm_set1_ps(invW2);
		const __m128 zeros = _mm_setzero_ps();
		const __m128 ones = _mm_set1_ps(1.0f);

		const auto baryConst = triangle.PrepareSIMDBarycentricSetup4();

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

				__m128 oneOverW = _mm_add_ps(_mm_add_ps(_mm_mul_ps(weightW, inverseW0), _mm_mul_ps(weightU, inverseW1)), _mm_mul_ps(weightV, inverseW2));
				__m128 perspectiveW = _mm_div_ps(ones, oneOverW);

				__m128 interpolatedDepth = _mm_add_ps(_mm_add_ps(
					_mm_mul_ps(weightW, _mm_set1_ps(depth0)),
					_mm_mul_ps(weightU, _mm_set1_ps(depth1))),
					_mm_mul_ps(weightV, _mm_set1_ps(depth2)));

				__m128 depthValidMask = _mm_and_ps(_mm_cmpge_ps(interpolatedDepth, zeros), _mm_cmple_ps(interpolatedDepth, ones));

				insideMask = _mm_and_ps(insideMask, depthValidMask);

				if (depthTest && depthRow)
				{
					__m128 bufferedDepth = _mm_loadu_ps(&depthRow[x]);
					__m128 depthPassMask = DepthPassesSSE(interpolatedDepth, bufferedDepth);

					insideMask = _mm_and_ps(insideMask, depthPassMask);
				}

				insideBits = _mm_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m128i sampledTexels = _mm_setzero_si128();

				if (texture)
				{
					__m128 interpolatedU = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(texCoord0OverW.x)),
						_mm_mul_ps(weightU, _mm_set1_ps(texCoord1OverW.x))),
						_mm_mul_ps(weightV, _mm_set1_ps(texCoord2OverW.x))), perspectiveW);

					__m128 interpolatedV = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(texCoord0OverW.y)),
						_mm_mul_ps(weightU, _mm_set1_ps(texCoord1OverW.y))),
						_mm_mul_ps(weightV, _mm_set1_ps(texCoord2OverW.y))), perspectiveW);

					alignas(16) float textureU[4];
					alignas(16) float textureV[4];

					_mm_store_ps(textureU, interpolatedU);
					_mm_store_ps(textureV, interpolatedV);

					alignas(16) uint32_t texels[4];

					texture->SampleNearest4_SSE(textureU, textureV, texels);
					sampledTexels = _mm_load_si128(reinterpret_cast<const __m128i*>(texels));
				}

				if (needsPerPixelWrite)
				{
					__m128 red = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.r)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.r))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.r))), perspectiveW);

					if (texture)
						red = _mm_mul_ps(red, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(sampledTexels, 24), _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					__m128 green = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.g)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.g))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.g))), perspectiveW);

					if (texture)
						green = _mm_mul_ps(green, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(sampledTexels, 16), _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					__m128 blue = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.b)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.b))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.b))), perspectiveW);

					if (texture)
						blue = _mm_mul_ps(blue, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(sampledTexels, 8), _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					__m128 alpha = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.a)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.a))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.a))), perspectiveW);

					if (texture)
						alpha = _mm_mul_ps(alpha, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(sampledTexels, _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					red = _mm_min_ps(_mm_max_ps(red, zeros), ones);
					green = _mm_min_ps(_mm_max_ps(green, zeros), ones);
					blue = _mm_min_ps(_mm_max_ps(blue, zeros), ones);
					alpha = _mm_min_ps(_mm_max_ps(alpha, zeros), ones);

					alignas(16) float sourceR[4], sourceG[4], sourceB[4], sourceA[4], depths[4];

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

							if (!AlphaTestPasses(source.a))
							{
								continue;
							}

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
					__m128 channel = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.r)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.r))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.r))), perspectiveW);

					if (texture)
						channel = _mm_mul_ps(channel, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(sampledTexels, 24), _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					__m128i packedColor = _mm_slli_epi32(_mm_cvtps_epi32(
						_mm_mul_ps(_mm_min_ps(_mm_max_ps(channel, zeros), ones), _mm_set1_ps(255.0f))), 24);

					channel = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.g)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.g))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.g))), perspectiveW);

					if (texture)
						channel = _mm_mul_ps(channel, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(sampledTexels, 16), _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					packedColor = _mm_or_si128(packedColor, _mm_slli_epi32(_mm_cvtps_epi32(
						_mm_mul_ps(_mm_min_ps(_mm_max_ps(channel, zeros), ones), _mm_set1_ps(255.0f))), 16));

					channel = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.b)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.b))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.b))), perspectiveW);

					if (texture)
						channel = _mm_mul_ps(channel, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(_mm_srli_epi32(sampledTexels, 8), _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					packedColor = _mm_or_si128(packedColor, _mm_slli_epi32(_mm_cvtps_epi32(
						_mm_mul_ps(_mm_min_ps(_mm_max_ps(channel, zeros), ones), _mm_set1_ps(255.0f))), 8));

					channel = _mm_mul_ps(_mm_add_ps(_mm_add_ps(
						_mm_mul_ps(weightW, _mm_set1_ps(color0OverW.a)),
						_mm_mul_ps(weightU, _mm_set1_ps(color1OverW.a))),
						_mm_mul_ps(weightV, _mm_set1_ps(color2OverW.a))), perspectiveW);

					if (texture)
						channel = _mm_mul_ps(channel, _mm_mul_ps(_mm_cvtepi32_ps(_mm_and_si128(sampledTexels, _mm_set1_epi32(0xFF))), _mm_set1_ps(1.0f / 255.0f)));

					packedColor = _mm_or_si128(packedColor, _mm_cvtps_epi32(
						_mm_mul_ps(_mm_min_ps(_mm_max_ps(channel, zeros), ones), _mm_set1_ps(255.0f))));

#ifdef OBSIDIAN_USE_SSE41
					if (insideBits == 0x0F)
					{
						_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), packedColor);

						if (depthWrite && depthRow)
						{
							_mm_storeu_ps(&depthRow[x], interpolatedDepth);
						}
					}
					else
					{
						__m128 oldColors = _mm_castsi128_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(&colorRow[x])));
						__m128 newColors = _mm_castsi128_ps(packedColor);
						__m128 blended = _mm_blendv_ps(oldColors, newColors, insideMask);

						_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), _mm_castps_si128(blended));

						if (depthWrite && depthRow)
						{
							__m128 oldDepth = _mm_loadu_ps(&depthRow[x]);
							__m128 newDepth = _mm_blendv_ps(oldDepth, interpolatedDepth, insideMask);

							_mm_storeu_ps(&depthRow[x], newDepth);
						}
					}
#else
					alignas(16) uint32_t colors[4];
					alignas(16) float depths[4];

					_mm_store_si128(reinterpret_cast<__m128i*>(colors), packedColor);
					_mm_store_ps(depths, interpolatedDepth);

					for (int i = 0; i < 4; ++i)
					{
						if (insideBits & (1 << i))
						{
							colorRow[x + i] = colors[i];

							if (depthWrite && depthRow)
							{
								depthRow[x + i] = depths[i];
							}
						}
					}
#endif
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

				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x]))
				{
					continue;
				}

				const glm::vec4 colorInterpolated = w * color0OverW + u * color1OverW + v * color2OverW;
				glm::vec4 color = colorInterpolated * correctedW;

				if (texture)
				{
					const glm::vec2 textureInterpolated = w * texCoord0OverW + u * texCoord1OverW + v * texCoord2OverW;
					const glm::vec2 textureCoordinate = textureInterpolated * correctedW;

					uint32_t texel = texture->Sample(textureCoordinate.x, textureCoordinate.y);

					float r;
					float g;
					float b;
					float a;

					ObsidianGL::Graphics::UnpackColorToFloat(texel, r, g, b, a);

					color.r *= r;
					color.g *= g;
					color.b *= b;
					color.a *= a;
				}

				if (!AlphaTestPasses(color.a))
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
#endif

	void RasterizeTriangle3D(const glm::vec4& p_vertex0, const glm::vec4& p_vertex1, const glm::vec4& p_vertex2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		if (GetActiveProgram())
		{
			RasterizeTriangle3D_Scalar(p_vertex0, p_vertex1, p_vertex2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);

			return;
		}

#ifdef OBSIDIAN_USE_AVX2
		RasterizeTriangle3D_AVX2(p_vertex0, p_vertex1, p_vertex2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
#elif defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
		RasterizeTriangle3D_SSE(p_vertex0, p_vertex1, p_vertex2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
#else
		RasterizeTriangle3D_Scalar(p_vertex0, p_vertex1, p_vertex2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
#endif
	}

	void RasterizePoint(const glm::vec4& p_clipPosition, const glm::vec4& p_color, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const float w = p_clipPosition.w;

		if (w <= 0.0f)
		{
			return;
		}

		const float absX = std::abs(p_clipPosition.x);
		const float absY = std::abs(p_clipPosition.y);
		const float absZ = std::abs(p_clipPosition.z);

		if (absX > w || absY > w || absZ > w)
		{
			return;
		}

		const uint32_t width = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t height = currentRenderContext.CurrentColorBuffer->Height;

		const float invW = 1.0f / w;
		const float ndcX = p_clipPosition.x * invW;
		const float ndcY = p_clipPosition.y * invW;
		const float ndcZ = p_clipPosition.z * invW;

		const float screenX = NdcToScreenX(ndcX);
		const float screenY = NdcToScreenY(ndcY);

		const float depth = ndcZ * 0.5f + 0.5f;

		if (depth < 0.0f || depth > 1.0f)
		{
			return;
		}

		const bool depthTest = IsDepthTestActive();
		const bool depthWrite = IsDepthWriteActive();

		const ObsidianGL::Graphics::Texture* texture = GetActiveTexture();

		glm::vec4 finalColor = p_color;

		if (texture != nullptr)
		{
			uint32_t texel0 = texture->Sample(p_textureCoordinate0.x, p_textureCoordinate0.y);

			float r0;
			float g0;
			float b0;
			float a0;

			ObsidianGL::Graphics::UnpackColorToFloat(texel0, r0, g0, b0, a0);
			finalColor *= glm::vec4(r0, g0, b0, a0);

			uint32_t texel1 = texture->Sample(p_textureCoordinate1.x, p_textureCoordinate1.y);

			float r1;
			float g1;
			float b1;
			float a1;

			ObsidianGL::Graphics::UnpackColorToFloat(texel1, r1, g1, b1, a1);
			finalColor *= glm::vec4(r1, g1, b1, a1);
		}

		const uint32_t packedColor = ObsidianGL::Graphics::PackColor(finalColor);

		const float pointSize = currentRenderContext.PointSize;
		const float halfSize = pointSize * 0.5f;

		const int32_t startX = std::max(OBSIDIAN_TILE_CLIP_MIN_X, static_cast<int32_t>(std::floor(screenX - halfSize)));
		const int32_t endX = std::min(OBSIDIAN_TILE_CLIP_MAX_X, static_cast<int32_t>(std::ceil(screenX + halfSize)));
		const int32_t startY = std::max(OBSIDIAN_TILE_CLIP_MIN_Y, static_cast<int32_t>(std::floor(screenY - halfSize)));
		const int32_t endY = std::min(OBSIDIAN_TILE_CLIP_MAX_Y, static_cast<int32_t>(std::ceil(screenY + halfSize)));

		if (startX > endX || startY > endY)
		{
			return;
		}

		const bool blendActive = IsBlendActive();
		const uint16_t blendSource = GetBlendSourceFactor();
		const uint16_t blendDestination = GetBlendDestinationFactor();
		const ColorMask colorMask = GetColorMask();
		const bool alphaTestActive = IsAlphaTestActive();
		const bool needsPerPixelWrite = blendActive || alphaTestActive || !colorMask.R || !colorMask.G || !colorMask.B || !colorMask.A;

		for (int32_t y = startY; y <= endY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			int32_t x = startX;

			if (needsPerPixelWrite)
			{
				for (; x <= endX; ++x)
				{
					if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x]))
					{
						continue;
					}

					if (!AlphaTestPasses(finalColor.a))
					{
						continue;
					}

					colorRow[x] = BlendAndMaskScalar(finalColor, colorRow[x], blendActive, blendSource, blendDestination, colorMask);

					if (depthWrite && depthRow)
					{
						depthRow[x] = depth;
					}
				}
			}
			else
			{
#ifdef OBSIDIAN_USE_AVX2
				const __m256 interpolatedDepth = _mm256_set1_ps(depth);
				const __m256i packedColorVector = _mm256_set1_epi32(static_cast<int32_t>(packedColor));

				for (; x + 7 <= endX; x += 8)
				{
					if (depthTest && depthRow)
					{
						__m256 bufferedDepth = _mm256_loadu_ps(&depthRow[x]);
						__m256 depthPassMask = DepthPassesAVX2(interpolatedDepth, bufferedDepth);

						int passBits = _mm256_movemask_ps(depthPassMask);

						if (passBits == 0)
						{
							continue;
						}

						if (passBits == 0xFF)
						{
							_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), packedColorVector);

							if (depthWrite)
							{
								_mm256_storeu_ps(&depthRow[x], interpolatedDepth);
							}
						}
						else
						{
							__m256 oldColors = _mm256_castsi256_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&colorRow[x])));
							__m256 newColors = _mm256_castsi256_ps(packedColorVector);
							__m256 blended = _mm256_blendv_ps(oldColors, newColors, depthPassMask);

							_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), _mm256_castps_si256(blended));

							if (depthWrite)
							{
								__m256 oldDepth = _mm256_loadu_ps(&depthRow[x]);
								__m256 newDepth = _mm256_blendv_ps(oldDepth, interpolatedDepth, depthPassMask);

								_mm256_storeu_ps(&depthRow[x], newDepth);
							}
						}
					}
					else
					{
						_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), packedColorVector);

						if (depthWrite && depthRow)
						{
							_mm256_storeu_ps(&depthRow[x], interpolatedDepth);
						}
					}
				}
#elif defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
				const __m128 interpolatedDepth = _mm_set1_ps(depth);
				const __m128i packedColorVector = _mm_set1_epi32(static_cast<int32_t>(packedColor));

				for (; x + 3 <= endX; x += 4)
				{
					if (depthTest && depthRow)
					{
						__m128 bufferedDepth = _mm_loadu_ps(&depthRow[x]);
						__m128 depthPassMask = DepthPassesSSE(interpolatedDepth, bufferedDepth);

						int passBits = _mm_movemask_ps(depthPassMask);

						if (passBits == 0)
						{
							continue;
						}

#ifdef OBSIDIAN_USE_SSE41
						if (passBits == 0x0F)
						{
							_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), packedColorVector);

							if (depthWrite)
							{
								_mm_storeu_ps(&depthRow[x], interpolatedDepth);
							}
						}
						else
						{
							__m128 oldColors = _mm_castsi128_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(&colorRow[x])));
							__m128 newColors = _mm_castsi128_ps(packedColorVector);
							__m128 blended = _mm_blendv_ps(oldColors, newColors, depthPassMask);

							_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), _mm_castps_si128(blended));

							if (depthWrite)
							{
								__m128 oldDepth = _mm_loadu_ps(&depthRow[x]);
								__m128 newDepth = _mm_blendv_ps(oldDepth, interpolatedDepth, depthPassMask);

								_mm_storeu_ps(&depthRow[x], newDepth);
							}
						}
#else
						for (int i = 0; i < 4; ++i)
						{
							if (passBits & (1 << i))
							{
								colorRow[x + i] = packedColor;

								if (depthWrite)
								{
									depthRow[x + i] = depth;
								}
							}
						}
#endif
					}
					else
					{
						_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), packedColorVector);

						if (depthWrite && depthRow)
						{
							_mm_storeu_ps(&depthRow[x], interpolatedDepth);
						}
					}
				}
#endif

				for (; x <= endX; ++x)
				{
					if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x]))
					{
						continue;
					}

					colorRow[x] = packedColor;

					if (depthWrite && depthRow)
					{
						depthRow[x] = depth;
					}
				}
			}
		}
	}

	void RasterizeLine(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1)
	{
		if (!currentRenderContext.CurrentColorBuffer)
		{
			return;
		}

		const float w0 = p_clipPosition0.w;
		const float w1 = p_clipPosition1.w;

		if (w0 <= 0.0f && w1 <= 0.0f)
		{
			return;
		}

		if ((p_clipPosition0.x < -w0 && p_clipPosition1.x < -w1)
			|| (p_clipPosition0.x > w0 && p_clipPosition1.x > w1)
			|| (p_clipPosition0.y < -w0 && p_clipPosition1.y < -w1)
			|| (p_clipPosition0.y > w0 && p_clipPosition1.y > w1)
			|| (p_clipPosition0.z < -w0 && p_clipPosition1.z < -w1)
			|| (p_clipPosition0.z > w0 && p_clipPosition1.z > w1))
		{
			return;
		}

		const uint32_t width = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t height = currentRenderContext.CurrentColorBuffer->Height;

		auto ProjectToScreen = [&](const glm::vec4& clipPosition, glm::vec2& screen, float& depth, float& invW)
			{
				if (clipPosition.w <= 0.0f)
				{
					return false;
				}

				invW = 1.0f / clipPosition.w;
				const float ndcX = clipPosition.x * invW;
				const float ndcY = clipPosition.y * invW;
				const float ndcZ = clipPosition.z * invW;

				screen.x = NdcToScreenX(ndcX);
				screen.y = NdcToScreenY(ndcY);
				depth = ndcZ * 0.5f + 0.5f;

				return true;
			};

		glm::vec2 screen0;
		glm::vec2 screen1;
		float depth0;
		float depth1;
		float invW0;
		float invW1;

		if (!ProjectToScreen(p_clipPosition0, screen0, depth0, invW0))
		{
			return;
		}

		if (!ProjectToScreen(p_clipPosition1, screen1, depth1, invW1))
		{
			return;
		}

		const bool depthTest = IsDepthTestActive();
		const bool depthWrite = IsDepthWriteActive();

		const ObsidianGL::Graphics::Texture* texture = GetActiveTexture();

		glm::vec4 finalColor0 = p_color0;
		glm::vec4 finalColor1 = p_color1;

		if (texture != nullptr)
		{
			uint32_t texel0 = texture->Sample(p_textureCoordinate0.x, p_textureCoordinate0.y);

			float r0;
			float g0;
			float b0;
			float a0;

			ObsidianGL::Graphics::UnpackColorToFloat(texel0, r0, g0, b0, a0);
			finalColor0 *= glm::vec4(r0, g0, b0, a0);

			uint32_t texel1 = texture->Sample(p_textureCoordinate1.x, p_textureCoordinate1.y);

			float r1;
			float g1;
			float b1;
			float a1;

			ObsidianGL::Graphics::UnpackColorToFloat(texel1, r1, g1, b1, a1);
			finalColor1 *= glm::vec4(r1, g1, b1, a1);
		}

		const float lineWidth = currentRenderContext.LineWidth;
		const float halfWidth = lineWidth * 0.5f;
		const float halfWidthSquared = halfWidth * halfWidth;

		const float deltaX = screen1.x - screen0.x;
		const float deltaY = screen1.y - screen0.y;
		const float lineLengthSquared = deltaX * deltaX + deltaY * deltaY;

		if (lineLengthSquared < 0.0001f)
		{
			const float midDepth = (depth0 + depth1) * 0.5f;
			const glm::vec4 midColor = (finalColor0 + finalColor1) * 0.5f;

			const bool blendActiveLocal = IsBlendActive();
			const uint16_t blendSourceLocal = GetBlendSourceFactor();
			const uint16_t blendDestinationLocal = GetBlendDestinationFactor();
			const ColorMask colorMaskLocal = GetColorMask();
			const bool alphaTestActiveLocal = IsAlphaTestActive();
			const bool needsBlendMask = blendActiveLocal || alphaTestActiveLocal || !colorMaskLocal.R || !colorMaskLocal.G || !colorMaskLocal.B || !colorMaskLocal.A;

			const uint32_t packedColor = ObsidianGL::Graphics::PackColor(midColor);

			const int32_t startX = std::max(OBSIDIAN_TILE_CLIP_MIN_X, static_cast<int32_t>(std::floor(screen0.x - halfWidth)));
			const int32_t endX = std::min(OBSIDIAN_TILE_CLIP_MAX_X, static_cast<int32_t>(std::ceil(screen0.x + halfWidth)));
			const int32_t startY = std::max(OBSIDIAN_TILE_CLIP_MIN_Y, static_cast<int32_t>(std::floor(screen0.y - halfWidth)));
			const int32_t endY = std::min(OBSIDIAN_TILE_CLIP_MAX_Y, static_cast<int32_t>(std::ceil(screen0.y + halfWidth)));

			for (int32_t y = startY; y <= endY; ++y)
			{
				RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
				Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

				for (int32_t x = startX; x <= endX; ++x)
				{
					const float dx = static_cast<float>(x) + 0.5f - screen0.x;
					const float dy = static_cast<float>(y) + 0.5f - screen0.y;

					if (dx * dx + dy * dy > halfWidthSquared)
					{
						continue;
					}

					if (depthTest && depthRow && midDepth >= depthRow[x])
					{
						continue;
					}

					if (needsBlendMask)
					{
						if (!AlphaTestPasses(midColor.a))
						{
							continue;
						}

						colorRow[x] = BlendAndMaskScalar(midColor, colorRow[x], blendActiveLocal, blendSourceLocal, blendDestinationLocal, colorMaskLocal);
					}
					else
					{
						colorRow[x] = packedColor;
					}

					if (depthWrite && depthRow)
					{
						depthRow[x] = midDepth;
					}
				}
			}

			return;
		}

		const float invLineLengthSquared = 1.0f / lineLengthSquared;

		const int32_t screenWidthMax = static_cast<int32_t>(width - 1);
		const int32_t screenHeightMax = static_cast<int32_t>(height - 1);

		const int32_t startX = std::max(OBSIDIAN_TILE_CLIP_MIN_X, static_cast<int32_t>(std::floor(std::min(screen0.x, screen1.x) - halfWidth - 1.0f)));
		const int32_t endX = std::min(OBSIDIAN_TILE_CLIP_MAX_X, static_cast<int32_t>(std::ceil(std::max(screen0.x, screen1.x) + halfWidth + 1.0f)));
		const int32_t startY = std::max(OBSIDIAN_TILE_CLIP_MIN_Y, static_cast<int32_t>(std::floor(std::min(screen0.y, screen1.y) - halfWidth - 1.0f)));
		const int32_t endY = std::min(OBSIDIAN_TILE_CLIP_MAX_Y, static_cast<int32_t>(std::ceil(std::max(screen0.y, screen1.y) + halfWidth + 1.0f)));

		if (startX > endX || startY > endY)
		{
			return;
		}

		const bool blendActive = IsBlendActive();
		const uint16_t blendSource = GetBlendSourceFactor();
		const uint16_t blendDestination = GetBlendDestinationFactor();
		const ColorMask colorMask = GetColorMask();
		const bool alphaTestActive = IsAlphaTestActive();
		const bool needsPerPixelWrite = blendActive || alphaTestActive || !colorMask.R || !colorMask.G || !colorMask.B || !colorMask.A;

		for (int32_t y = startY; y <= endY; ++y)
		{
			RGBA8* colorRow = currentRenderContext.CurrentColorBuffer->GetRow(static_cast<uint32_t>(y));
			Depth* depthRow = (depthTest || depthWrite) ? currentRenderContext.CurrentDepthBuffer->GetRow(static_cast<uint32_t>(y)) : nullptr;

			const float pixelCenterY = static_cast<float>(y) + 0.5f;
			const float pixelCenterYOffset = pixelCenterY - screen0.y;

			int32_t x = startX;

#ifdef OBSIDIAN_USE_AVX2
			const __m256 lineDeltaX = _mm256_set1_ps(deltaX);
			const __m256 lineDeltaY = _mm256_set1_ps(deltaY);

			const __m256 inverseLineLengthSquared = _mm256_set1_ps(invLineLengthSquared);

			const __m256 lineStartX = _mm256_set1_ps(screen0.x);
			const __m256 lineStartY = _mm256_set1_ps(screen0.y);

			const __m256 halfWidthSquaredVector = _mm256_set1_ps(halfWidthSquared);

			const __m256 lineStartDepth = _mm256_set1_ps(depth0);
			const __m256 lineEndDepth = _mm256_set1_ps(depth1);

			const __m256 pixelYMinusStartY = _mm256_set1_ps(pixelCenterYOffset);

			const __m256 startRed = _mm256_set1_ps(finalColor0.r);
			const __m256 startGreen = _mm256_set1_ps(finalColor0.g);
			const __m256 startBlue = _mm256_set1_ps(finalColor0.b);
			const __m256 startAlpha = _mm256_set1_ps(finalColor0.a);
			const __m256 endRed = _mm256_set1_ps(finalColor1.r);
			const __m256 endGreen = _mm256_set1_ps(finalColor1.g);
			const __m256 endBlue = _mm256_set1_ps(finalColor1.b);
			const __m256 endAlpha = _mm256_set1_ps(finalColor1.a);

			for (; x + 7 <= endX; x += 8)
			{
				__m256 pixelX = _mm256_add_ps(_mm256_add_ps(_mm256_set1_ps(static_cast<float>(x)), _mm256_set_ps(7.0f, 6.0f, 5.0f, 4.0f, 3.0f, 2.0f, 1.0f, 0.0f)), _mm256_set1_ps(0.5f));

				__m256 pixelXMinusStartX = _mm256_sub_ps(pixelX, lineStartX);

				__m256 lineT = _mm256_mul_ps(_mm256_add_ps(_mm256_mul_ps(pixelXMinusStartX, lineDeltaX), _mm256_mul_ps(pixelYMinusStartY, lineDeltaY)), inverseLineLengthSquared);

				lineT = _mm256_min_ps(_mm256_max_ps(lineT, _mm256_setzero_ps()), _mm256_set1_ps(1.0f));

				__m256 closestX = _mm256_add_ps(lineStartX, _mm256_mul_ps(lineT, lineDeltaX));
				__m256 closestY = _mm256_add_ps(lineStartY, _mm256_mul_ps(lineT, lineDeltaY));

				__m256 pixelDistanceX = _mm256_sub_ps(pixelX, closestX);
				__m256 pixelDistanceY = _mm256_sub_ps(_mm256_set1_ps(pixelCenterY), closestY);
				__m256 pixelDistanceSquared = _mm256_add_ps(_mm256_mul_ps(pixelDistanceX, pixelDistanceX), _mm256_mul_ps(pixelDistanceY, pixelDistanceY));

				__m256 insideMask = _mm256_cmp_ps(pixelDistanceSquared, halfWidthSquaredVector, _CMP_LE_OQ);

				int insideBits = _mm256_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m256 interpolatedDepth = _mm256_add_ps(_mm256_mul_ps(_mm256_sub_ps(_mm256_set1_ps(1.0f), lineT), lineStartDepth), _mm256_mul_ps(lineT, lineEndDepth));

				__m256 depthValidMask = _mm256_and_ps(_mm256_cmp_ps(interpolatedDepth, _mm256_setzero_ps(), _CMP_GE_OQ), _mm256_cmp_ps(interpolatedDepth, _mm256_set1_ps(1.0f), _CMP_LE_OQ));

				insideMask = _mm256_and_ps(insideMask, depthValidMask);

				if (depthTest && depthRow)
				{
					__m256 bufferedDepth = _mm256_loadu_ps(&depthRow[x]);
					__m256 depthPassMask = DepthPassesAVX2(interpolatedDepth, bufferedDepth);

					insideMask = _mm256_and_ps(insideMask, depthPassMask);
				}

				insideBits = _mm256_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m256 oneMinusLineT = _mm256_sub_ps(_mm256_set1_ps(1.0f), lineT);

				__m256 red = _mm256_add_ps(_mm256_mul_ps(oneMinusLineT, startRed), _mm256_mul_ps(lineT, endRed));
				__m256 green = _mm256_add_ps(_mm256_mul_ps(oneMinusLineT, startGreen), _mm256_mul_ps(lineT, endGreen));
				__m256 blue = _mm256_add_ps(_mm256_mul_ps(oneMinusLineT, startBlue), _mm256_mul_ps(lineT, endBlue));
				__m256 alpha = _mm256_add_ps(_mm256_mul_ps(oneMinusLineT, startAlpha), _mm256_mul_ps(lineT, endAlpha));

				if (needsPerPixelWrite)
				{
					alignas(32) float sourceR[8], sourceG[8], sourceB[8], sourceA[8], depths[8];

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

							if (!AlphaTestPasses(source.a))
							{
								continue;
							}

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
					__m256i packedColor = _mm256_slli_epi32(_mm256_cvtps_epi32(_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(red, _mm256_setzero_ps()), _mm256_set1_ps(1.0f)), _mm256_set1_ps(255.0f))), 24);
					packedColor = _mm256_or_si256(packedColor, _mm256_slli_epi32(_mm256_cvtps_epi32(_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(green, _mm256_setzero_ps()), _mm256_set1_ps(1.0f)), _mm256_set1_ps(255.0f))), 16));
					packedColor = _mm256_or_si256(packedColor, _mm256_slli_epi32(_mm256_cvtps_epi32(_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(blue, _mm256_setzero_ps()), _mm256_set1_ps(1.0f)), _mm256_set1_ps(255.0f))), 8));
					packedColor = _mm256_or_si256(packedColor, _mm256_cvtps_epi32(_mm256_mul_ps(_mm256_min_ps(_mm256_max_ps(alpha, _mm256_setzero_ps()), _mm256_set1_ps(1.0f)), _mm256_set1_ps(255.0f))));

					if (insideBits == 0xFF)
					{
						_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), packedColor);

						if (depthWrite && depthRow)
						{
							_mm256_storeu_ps(&depthRow[x], interpolatedDepth);
						}
					}
					else
					{
						__m256 oldColors = _mm256_castsi256_ps(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(&colorRow[x])));
						__m256 newColors = _mm256_castsi256_ps(packedColor);
						__m256 blended = _mm256_blendv_ps(oldColors, newColors, insideMask);

						_mm256_storeu_si256(reinterpret_cast<__m256i*>(&colorRow[x]), _mm256_castps_si256(blended));

						if (depthWrite && depthRow)
						{
							__m256 oldDepth = _mm256_loadu_ps(&depthRow[x]);
							__m256 newDepth = _mm256_blendv_ps(oldDepth, interpolatedDepth, insideMask);

							_mm256_storeu_ps(&depthRow[x], newDepth);
						}
					}
				}
			}
#elif defined(OBSIDIAN_USE_SSE) || defined(OBSIDIAN_USE_SSE41)
			const __m128 lineDeltaX = _mm_set1_ps(deltaX);
			const __m128 lineDeltaY = _mm_set1_ps(deltaY);
			const __m128 inverseLineLengthSquared = _mm_set1_ps(invLineLengthSquared);
			const __m128 lineStartX = _mm_set1_ps(screen0.x);
			const __m128 lineStartY = _mm_set1_ps(screen0.y);
			const __m128 halfWidthSquaredVector = _mm_set1_ps(halfWidthSquared);
			const __m128 lineStartDepth = _mm_set1_ps(depth0);
			const __m128 lineEndDepth = _mm_set1_ps(depth1);
			const __m128 zeros = _mm_setzero_ps();
			const __m128 pixelYMinusStartY = _mm_set1_ps(pixelCenterYOffset);
			const __m128 startRed = _mm_set1_ps(finalColor0.r);
			const __m128 startGreen = _mm_set1_ps(finalColor0.g);
			const __m128 startBlue = _mm_set1_ps(finalColor0.b);
			const __m128 startAlpha = _mm_set1_ps(finalColor0.a);
			const __m128 endRed = _mm_set1_ps(finalColor1.r);
			const __m128 endGreen = _mm_set1_ps(finalColor1.g);
			const __m128 endBlue = _mm_set1_ps(finalColor1.b);
			const __m128 endAlpha = _mm_set1_ps(finalColor1.a);

			for (; x + 3 <= endX; x += 4)
			{
				__m128 pixelX = _mm_add_ps(_mm_add_ps(_mm_set1_ps(static_cast<float>(x)), _mm_set_ps(3.0f, 2.0f, 1.0f, 0.0f)), _mm_set1_ps(0.5f));
				__m128 pixelXMinusStartX = _mm_sub_ps(pixelX, lineStartX);
				__m128 lineT = _mm_mul_ps(_mm_add_ps(_mm_mul_ps(pixelXMinusStartX, lineDeltaX), _mm_mul_ps(pixelYMinusStartY, lineDeltaY)), inverseLineLengthSquared);
				lineT = _mm_min_ps(_mm_max_ps(lineT, zeros), _mm_set1_ps(1.0f));

				__m128 closestX = _mm_add_ps(lineStartX, _mm_mul_ps(lineT, lineDeltaX));
				__m128 closestY = _mm_add_ps(lineStartY, _mm_mul_ps(lineT, lineDeltaY));
				__m128 pixelDistanceX = _mm_sub_ps(pixelX, closestX);
				__m128 pixelDistanceY = _mm_sub_ps(_mm_set1_ps(pixelCenterY), closestY);
				__m128 pixelDistanceSquared = _mm_add_ps(_mm_mul_ps(pixelDistanceX, pixelDistanceX), _mm_mul_ps(pixelDistanceY, pixelDistanceY));
				__m128 insideMask = _mm_cmple_ps(pixelDistanceSquared, halfWidthSquaredVector);
				int insideBits = _mm_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m128 interpolatedDepth = _mm_add_ps(_mm_mul_ps(_mm_sub_ps(_mm_set1_ps(1.0f), lineT), lineStartDepth), _mm_mul_ps(lineT, lineEndDepth));
				__m128 depthValidMask = _mm_and_ps(_mm_cmpge_ps(interpolatedDepth, zeros), _mm_cmple_ps(interpolatedDepth, _mm_set1_ps(1.0f)));

				insideMask = _mm_and_ps(insideMask, depthValidMask);

				if (depthTest && depthRow)
				{
					__m128 bufferedDepth = _mm_loadu_ps(&depthRow[x]);
					__m128 depthPassMask = DepthPassesSSE(interpolatedDepth, bufferedDepth);

					insideMask = _mm_and_ps(insideMask, depthPassMask);
				}

				insideBits = _mm_movemask_ps(insideMask);

				if (insideBits == 0)
				{
					continue;
				}

				__m128 oneMinusLineT = _mm_sub_ps(_mm_set1_ps(1.0f), lineT);
				__m128 red = _mm_add_ps(_mm_mul_ps(oneMinusLineT, startRed), _mm_mul_ps(lineT, endRed));
				__m128 green = _mm_add_ps(_mm_mul_ps(oneMinusLineT, startGreen), _mm_mul_ps(lineT, endGreen));
				__m128 blue = _mm_add_ps(_mm_mul_ps(oneMinusLineT, startBlue), _mm_mul_ps(lineT, endBlue));
				__m128 alpha = _mm_add_ps(_mm_mul_ps(oneMinusLineT, startAlpha), _mm_mul_ps(lineT, endAlpha));

				if (needsPerPixelWrite)
				{
					alignas(16) float sourceR[4], sourceG[4], sourceB[4], sourceA[4], depths[4];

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

							if (!AlphaTestPasses(source.a))
							{
								continue;
							}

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
					__m128i packedColor = _mm_slli_epi32(_mm_cvtps_epi32(_mm_mul_ps(_mm_min_ps(_mm_max_ps(red, zeros), _mm_set1_ps(1.0f)), _mm_set1_ps(255.0f))), 24);
					packedColor = _mm_or_si128(packedColor, _mm_slli_epi32(_mm_cvtps_epi32(_mm_mul_ps(_mm_min_ps(_mm_max_ps(green, zeros), _mm_set1_ps(1.0f)), _mm_set1_ps(255.0f))), 16));
					packedColor = _mm_or_si128(packedColor, _mm_slli_epi32(_mm_cvtps_epi32(_mm_mul_ps(_mm_min_ps(_mm_max_ps(blue, zeros), _mm_set1_ps(1.0f)), _mm_set1_ps(255.0f))), 8));
					packedColor = _mm_or_si128(packedColor, _mm_cvtps_epi32(_mm_mul_ps(_mm_min_ps(_mm_max_ps(alpha, zeros), _mm_set1_ps(1.0f)), _mm_set1_ps(255.0f))));

#ifdef OBSIDIAN_USE_SSE41
					if (insideBits == 0x0F)
					{
						_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), packedColor);

						if (depthWrite && depthRow)
						{
							_mm_storeu_ps(&depthRow[x], interpolatedDepth);
						}
					}
					else
					{
						__m128 oldColors = _mm_castsi128_ps(_mm_loadu_si128(reinterpret_cast<const __m128i*>(&colorRow[x])));
						__m128 newColors = _mm_castsi128_ps(packedColor);
						__m128 blended = _mm_blendv_ps(oldColors, newColors, insideMask);

						_mm_storeu_si128(reinterpret_cast<__m128i*>(&colorRow[x]), _mm_castps_si128(blended));

						if (depthWrite && depthRow)
						{
							__m128 oldDepth = _mm_loadu_ps(&depthRow[x]);
							__m128 newDepth = _mm_blendv_ps(oldDepth, interpolatedDepth, insideMask);

							_mm_storeu_ps(&depthRow[x], newDepth);
						}
					}
#else
					alignas(16) uint32_t colors[4];
					alignas(16) float depths[4];

					_mm_store_si128(reinterpret_cast<__m128i*>(colors), packedColor);
					_mm_store_ps(depths, interpolatedDepth);

					for (int i = 0; i < 4; ++i)
					{
						if (insideBits & (1 << i))
						{
							colorRow[x + i] = colors[i];

							if (depthWrite && depthRow)
							{
								depthRow[x + i] = depths[i];
							}
						}
					}
#endif
				}
			}
#endif

			for (; x <= endX; ++x)
			{
				const float pixelCenterX = static_cast<float>(x) + 0.5f;
				const float pixelCenterXOffset = pixelCenterX - screen0.x;
				float t = (pixelCenterXOffset * deltaX + pixelCenterYOffset * deltaY) * invLineLengthSquared;

				t = std::max(0.0f, std::min(1.0f, t));

				const float closestX = screen0.x + t * deltaX;
				const float closestY = screen0.y + t * deltaY;
				const float dx = pixelCenterX - closestX;
				const float dy = pixelCenterY - closestY;
				const float distSquared = dx * dx + dy * dy;

				if (distSquared > halfWidthSquared)
				{
					continue;
				}

				const float depth = depth0 * (1.0f - t) + depth1 * t;

				if (depth < 0.0f || depth > 1.0f)
				{
					continue;
				}

				if (depthTest && depthRow && !DepthPassesScalar(depth, depthRow[x]))
				{
					continue;
				}

				const glm::vec4 color = finalColor0 * (1.0f - t) + finalColor1 * t;

				if (!AlphaTestPasses(color.a))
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

	void RasterizeTriangleWireframe(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		RasterizeLine(p_clipPosition0, p_clipPosition1, p_color0, p_color1, p_textureCoordinate0, p_textureCoordinate1);
		RasterizeLine(p_clipPosition1, p_clipPosition2, p_color1, p_color2, p_textureCoordinate1, p_textureCoordinate2);
		RasterizeLine(p_clipPosition2, p_clipPosition0, p_color2, p_color0, p_textureCoordinate2, p_textureCoordinate0);
	}

	void RasterizeTrianglePoints(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		RasterizePoint(p_clipPosition0, p_color0, p_textureCoordinate0, p_textureCoordinate1);
		RasterizePoint(p_clipPosition1, p_color1, p_textureCoordinate1, p_textureCoordinate2);
		RasterizePoint(p_clipPosition2, p_color2, p_textureCoordinate2, p_textureCoordinate0);
	}

	uint16_t DeterminePolygonMode(const glm::vec2& p_screen0, const glm::vec2& p_screen1, const glm::vec2& p_screen2)
	{
		const float area = (p_screen1.x - p_screen0.x) * (p_screen2.y - p_screen0.y) - (p_screen1.y - p_screen0.y) * (p_screen2.x - p_screen0.x);

		const bool isFrontFacing = (GetFrontFace() == OGL_CCW) ? (area < 0.0f) : (area > 0.0f);

		return isFrontFacing ? currentRenderContext.PolygonModeFront : currentRenderContext.PolygonModeBack;
	}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	void BinTrianglePrimitive(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;

		auto BuildProgramContext = []()
			{
				ObsidianGL::Rasterization::Tiling::ProgramContext context;

				if (currentProgram)
				{
					context.Uniforms = currentUniforms;
					context.Varyings = currentVaryings;
					context.ResolvedTextureCount = currentResolvedTextureCount;

					if (currentResolvedTextures && currentResolvedTextureCount > 0)
					{
						std::memcpy(context.ResolvedTextures, currentResolvedTextures, currentResolvedTextureCount * sizeof(const ObsidianGL::Graphics::Texture*));
					}
				}

				return context;
			};

		if (p_clipPosition0.w <= 0.0f || p_clipPosition1.w <= 0.0f || p_clipPosition2.w <= 0.0f)
		{
			ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

			primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::TRIANGLE;
			primitive.ClipPos[0] = p_clipPosition0; primitive.ClipPos[1] = p_clipPosition1; primitive.ClipPos[2] = p_clipPosition2;
			primitive.Color[0] = p_color0; primitive.Color[1] = p_color1; primitive.Color[2] = p_color2;
			primitive.TexCoord[0] = p_textureCoordinate0; primitive.TexCoord[1] = p_textureCoordinate1; primitive.TexCoord[2] = p_textureCoordinate2;
			primitive.MinX = 0; primitive.MinY = 0;
			primitive.MaxX = static_cast<int32_t>(frameBufferWidth - 1); primitive.MaxY = static_cast<int32_t>(frameBufferHeight - 1);
			primitive.Texture = GetActiveTexture();
			primitive.DepthTest = (currentRenderContext.State & OGL_DEPTH_TEST) && currentRenderContext.CurrentDepthBuffer;
			primitive.DepthWrite = (currentRenderContext.State & OGL_DEPTH_WRITE) && currentRenderContext.CurrentDepthBuffer;
			primitive.BlendEnabled = (currentRenderContext.State & OGL_BLEND) != 0;
			primitive.BlendSource = currentRenderContext.BlendSource;
			primitive.BlendDestination = currentRenderContext.BlendDestination;
			primitive.ColorMaskR = currentRenderContext.ColorMaskR;
			primitive.ColorMaskG = currentRenderContext.ColorMaskG;
			primitive.ColorMaskB = currentRenderContext.ColorMaskB;
			primitive.ColorMaskA = currentRenderContext.ColorMaskA;
			primitive.CullEnabled = (currentRenderContext.State & OGL_CULL_FACE) != 0;
			primitive.CullFace = currentRenderContext.CullFace;
			primitive.FrontFace = currentRenderContext.FrontFace;
			primitive.DepthFunc = currentRenderContext.DepthFunc;
			primitive.AlphaTestEnabled = (currentRenderContext.State & OGL_ALPHA_TEST) != 0;
			primitive.AlphaFunc = currentRenderContext.AlphaFunc;
			primitive.AlphaRef = currentRenderContext.AlphaRef;
			primitive.ActiveProgram = currentProgram;
			tileRasterizerInstance.BinPrimitive(primitive, BuildProgramContext());

			return;
		}

		const float invW0 = 1.0f / p_clipPosition0.w;
		const float invW1 = 1.0f / p_clipPosition1.w;
		const float invW2 = 1.0f / p_clipPosition2.w;

		const float screen0X = NdcToScreenX(p_clipPosition0.x * invW0);
		const float screen0Y = NdcToScreenY(p_clipPosition0.y * invW0);
		const float screen1X = NdcToScreenX(p_clipPosition1.x * invW1);
		const float screen1Y = NdcToScreenY(p_clipPosition1.y * invW1);
		const float screen2X = NdcToScreenX(p_clipPosition2.x * invW2);
		const float screen2Y = NdcToScreenY(p_clipPosition2.y * invW2);

		ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

		primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::TRIANGLE;
		primitive.ClipPos[0] = p_clipPosition0; primitive.ClipPos[1] = p_clipPosition1; primitive.ClipPos[2] = p_clipPosition2;
		primitive.Color[0] = p_color0; primitive.Color[1] = p_color1; primitive.Color[2] = p_color2;
		primitive.TexCoord[0] = p_textureCoordinate0; primitive.TexCoord[1] = p_textureCoordinate1; primitive.TexCoord[2] = p_textureCoordinate2;
		primitive.MinX = std::max(0, static_cast<int32_t>(std::floor(std::min({ screen0X, screen1X, screen2X }))));
		primitive.MinY = std::max(0, static_cast<int32_t>(std::floor(std::min({ screen0Y, screen1Y, screen2Y }))));
		primitive.MaxX = std::min(static_cast<int32_t>(frameBufferWidth - 1), static_cast<int32_t>(std::ceil(std::max({ screen0X, screen1X, screen2X }))));
		primitive.MaxY = std::min(static_cast<int32_t>(frameBufferHeight - 1), static_cast<int32_t>(std::ceil(std::max({ screen0Y, screen1Y, screen2Y }))));
		primitive.Texture = GetActiveTexture();
		primitive.DepthTest = (currentRenderContext.State & OGL_DEPTH_TEST) && currentRenderContext.CurrentDepthBuffer;
		primitive.DepthWrite = (currentRenderContext.State & OGL_DEPTH_WRITE) && currentRenderContext.CurrentDepthBuffer;
		primitive.BlendEnabled = (currentRenderContext.State & OGL_BLEND) != 0;
		primitive.BlendSource = currentRenderContext.BlendSource;
		primitive.BlendDestination = currentRenderContext.BlendDestination;
		primitive.ColorMaskR = currentRenderContext.ColorMaskR;
		primitive.ColorMaskG = currentRenderContext.ColorMaskG;
		primitive.ColorMaskB = currentRenderContext.ColorMaskB;
		primitive.ColorMaskA = currentRenderContext.ColorMaskA;
		primitive.CullEnabled = (currentRenderContext.State & OGL_CULL_FACE) != 0;
		primitive.CullFace = currentRenderContext.CullFace;
		primitive.FrontFace = currentRenderContext.FrontFace;
		primitive.DepthFunc = currentRenderContext.DepthFunc;
		primitive.AlphaTestEnabled = (currentRenderContext.State & OGL_ALPHA_TEST) != 0;
		primitive.AlphaFunc = currentRenderContext.AlphaFunc;
		primitive.AlphaRef = currentRenderContext.AlphaRef;
		primitive.ActiveProgram = currentProgram;
		tileRasterizerInstance.BinPrimitive(primitive, BuildProgramContext());
	}

	void BinLinePrimitive(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1)
	{
		const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;
		const float lineHalf = currentRenderContext.LineWidth * 0.5f + 1.0f;

		float screenMinX;
		float screenMinY;
		float screenMaxX;
		float screenMaxY;

		if (p_clipPosition0.w <= 0.0f || p_clipPosition1.w <= 0.0f)
		{
			screenMinX = 0; screenMinY = 0;
			screenMaxX = static_cast<float>(frameBufferWidth - 1); screenMaxY = static_cast<float>(frameBufferHeight - 1);
		}
		else
		{
			const float screen0X = NdcToScreenX(p_clipPosition0.x / p_clipPosition0.w);
			const float screen0Y = NdcToScreenY(p_clipPosition0.y / p_clipPosition0.w);
			const float screen1X = NdcToScreenX(p_clipPosition1.x / p_clipPosition1.w);
			const float screen1Y = NdcToScreenY(p_clipPosition1.y / p_clipPosition1.w);

			screenMinX = std::min(screen0X, screen1X) - lineHalf;
			screenMaxX = std::max(screen0X, screen1X) + lineHalf;
			screenMinY = std::min(screen0Y, screen1Y) - lineHalf;
			screenMaxY = std::max(screen0Y, screen1Y) + lineHalf;
		}

		ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

		primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::LINE;
		primitive.ClipPos[0] = p_clipPosition0; primitive.ClipPos[1] = p_clipPosition1;
		primitive.Color[0] = p_color0; primitive.Color[1] = p_color1;
		primitive.TexCoord[0] = p_textureCoordinate0; primitive.TexCoord[1] = p_textureCoordinate1;
		primitive.MinX = std::max(0, static_cast<int32_t>(std::floor(screenMinX)));
		primitive.MinY = std::max(0, static_cast<int32_t>(std::floor(screenMinY)));
		primitive.MaxX = std::min(static_cast<int32_t>(frameBufferWidth - 1), static_cast<int32_t>(std::ceil(screenMaxX)));
		primitive.MaxY = std::min(static_cast<int32_t>(frameBufferHeight - 1), static_cast<int32_t>(std::ceil(screenMaxY)));
		primitive.Texture = GetActiveTexture();
		primitive.DepthTest = (currentRenderContext.State & OGL_DEPTH_TEST) && currentRenderContext.CurrentDepthBuffer;
		primitive.DepthWrite = (currentRenderContext.State & OGL_DEPTH_WRITE) && currentRenderContext.CurrentDepthBuffer;
		primitive.BlendEnabled = (currentRenderContext.State & OGL_BLEND) != 0;
		primitive.BlendSource = currentRenderContext.BlendSource;
		primitive.BlendDestination = currentRenderContext.BlendDestination;
		primitive.ColorMaskR = currentRenderContext.ColorMaskR;
		primitive.ColorMaskG = currentRenderContext.ColorMaskG;
		primitive.ColorMaskB = currentRenderContext.ColorMaskB;
		primitive.ColorMaskA = currentRenderContext.ColorMaskA;
		primitive.CullEnabled = (currentRenderContext.State & OGL_CULL_FACE) != 0;
		primitive.CullFace = currentRenderContext.CullFace;
		primitive.FrontFace = currentRenderContext.FrontFace;
		primitive.DepthFunc = currentRenderContext.DepthFunc;
		primitive.AlphaTestEnabled = (currentRenderContext.State & OGL_ALPHA_TEST) != 0;
		primitive.AlphaFunc = currentRenderContext.AlphaFunc;
		primitive.AlphaRef = currentRenderContext.AlphaRef;
		tileRasterizerInstance.BinPrimitive(primitive, ObsidianGL::Rasterization::Tiling::ProgramContext{});
	}

	void BinPointPrimitive(const glm::vec4& p_clipPosition, const glm::vec4& p_color, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1)
	{
		const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;
		const float pointHalf = currentRenderContext.PointSize * 0.5f + 1.0f;

		float screenMinX;
		float screenMinY;
		float screenMaxX;
		float screenMaxY;

		if (p_clipPosition.w <= 0.0f)
		{
			screenMinX = 0; screenMinY = 0;
			screenMaxX = static_cast<float>(frameBufferWidth - 1); screenMaxY = static_cast<float>(frameBufferHeight - 1);
		}
		else
		{
			const float sx = NdcToScreenX(p_clipPosition.x / p_clipPosition.w);
			const float sy = NdcToScreenY(p_clipPosition.y / p_clipPosition.w);

			screenMinX = sx - pointHalf;
			screenMaxX = sx + pointHalf;
			screenMinY = sy - pointHalf;
			screenMaxY = sy + pointHalf;
		}

		ObsidianGL::Rasterization::Tiling::BinnedPrimitive primitive;

		primitive.Type = ObsidianGL::Rasterization::Tiling::EPrimitiveType::POINT;
		primitive.ClipPos[0] = p_clipPosition;
		primitive.Color[0] = p_color;
		primitive.TexCoord[0] = p_textureCoordinate0; primitive.TexCoord[1] = p_textureCoordinate1;
		primitive.MinX = std::max(0, static_cast<int32_t>(std::floor(screenMinX)));
		primitive.MinY = std::max(0, static_cast<int32_t>(std::floor(screenMinY)));
		primitive.MaxX = std::min(static_cast<int32_t>(frameBufferWidth - 1), static_cast<int32_t>(std::ceil(screenMaxX)));
		primitive.MaxY = std::min(static_cast<int32_t>(frameBufferHeight - 1), static_cast<int32_t>(std::ceil(screenMaxY)));
		primitive.Texture = GetActiveTexture();
		primitive.DepthTest = (currentRenderContext.State & OGL_DEPTH_TEST) && currentRenderContext.CurrentDepthBuffer;
		primitive.DepthWrite = (currentRenderContext.State & OGL_DEPTH_WRITE) && currentRenderContext.CurrentDepthBuffer;
		primitive.BlendEnabled = (currentRenderContext.State & OGL_BLEND) != 0;
		primitive.BlendSource = currentRenderContext.BlendSource;
		primitive.BlendDestination = currentRenderContext.BlendDestination;
		primitive.ColorMaskR = currentRenderContext.ColorMaskR;
		primitive.ColorMaskG = currentRenderContext.ColorMaskG;
		primitive.ColorMaskB = currentRenderContext.ColorMaskB;
		primitive.ColorMaskA = currentRenderContext.ColorMaskA;
		primitive.CullEnabled = (currentRenderContext.State & OGL_CULL_FACE) != 0;
		primitive.CullFace = currentRenderContext.CullFace;
		primitive.FrontFace = currentRenderContext.FrontFace;
		primitive.DepthFunc = currentRenderContext.DepthFunc;
		primitive.AlphaTestEnabled = (currentRenderContext.State & OGL_ALPHA_TEST) != 0;
		primitive.AlphaFunc = currentRenderContext.AlphaFunc;
		primitive.AlphaRef = currentRenderContext.AlphaRef;
		tileRasterizerInstance.BinPrimitive(primitive, ObsidianGL::Rasterization::Tiling::ProgramContext{});
	}
#endif

	void DispatchTriangle(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileRasterizerInstance.Initialized)
		{
			const uint32_t frameBufferWidth = currentRenderContext.CurrentColorBuffer->Width;
			const uint32_t frameBufferHeight = currentRenderContext.CurrentColorBuffer->Height;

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
				BinTrianglePrimitive(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);

				return;
			}
			else if (effectiveMode == OGL_LINE)
			{
				BinLinePrimitive(p_clipPosition0, p_clipPosition1, p_color0, p_color1, p_textureCoordinate0, p_textureCoordinate1);
				BinLinePrimitive(p_clipPosition1, p_clipPosition2, p_color1, p_color2, p_textureCoordinate1, p_textureCoordinate2);
				BinLinePrimitive(p_clipPosition2, p_clipPosition0, p_color2, p_color0, p_textureCoordinate2, p_textureCoordinate0);

				return;
			}
			else
			{
				BinPointPrimitive(p_clipPosition0, p_color0, p_textureCoordinate0, p_textureCoordinate1);
				BinPointPrimitive(p_clipPosition1, p_color1, p_textureCoordinate1, p_textureCoordinate2);
				BinPointPrimitive(p_clipPosition2, p_color2, p_textureCoordinate2, p_textureCoordinate0);

				return;
			}
		}
#endif

		if (currentRenderContext.PolygonModeFront == OGL_FILL && currentRenderContext.PolygonModeBack == OGL_FILL)
		{
			RasterizeTriangle3D(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);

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
				RasterizeTriangle3D(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
				break;

			case OGL_LINE:
				RasterizeTriangleWireframe(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
				break;

			case OGL_POINT:
				RasterizeTrianglePoints(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
				break;
			}

			return;
		}

		const uint32_t screenWidth = currentRenderContext.CurrentColorBuffer->Width;
		const uint32_t screenHeight = currentRenderContext.CurrentColorBuffer->Height;

		const glm::vec2 screenVertex0(NdcToScreenX(p_clipPosition0.x / w0), NdcToScreenY(p_clipPosition0.y / w0));
		const glm::vec2 screenVertex1(NdcToScreenX(p_clipPosition1.x / w1), NdcToScreenY(p_clipPosition1.y / w1));
		const glm::vec2 screenVertex2(NdcToScreenX(p_clipPosition2.x / w2), NdcToScreenY(p_clipPosition2.y / w2));

		const uint16_t mode = DeterminePolygonMode(screenVertex0, screenVertex1, screenVertex2);

		if (mode == OGL_LINE)
		{
			RasterizeTriangleWireframe(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
		}
		else if (mode == OGL_POINT)
		{
			RasterizeTrianglePoints(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
		}
		else
		{
			RasterizeTriangle3D(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);
		}
	}

	void ClipAndRasterizeTriangle(const glm::vec4& p_clipPosition0, const glm::vec4& p_clipPosition1, const glm::vec4& p_clipPosition2, const glm::vec4& p_color0, const glm::vec4& p_color1, const glm::vec4& p_color2, const glm::vec3& p_normal0, const glm::vec3& p_normal1, const glm::vec3& p_normal2, const glm::vec2& p_textureCoordinate0, const glm::vec2& p_textureCoordinate1, const glm::vec2& p_textureCoordinate2)
	{
		uint8_t code0 = ObsidianGL::Geometry::Clipper::ComputeOutcode(p_clipPosition0);
		uint8_t code1 = ObsidianGL::Geometry::Clipper::ComputeOutcode(p_clipPosition1);
		uint8_t code2 = ObsidianGL::Geometry::Clipper::ComputeOutcode(p_clipPosition2);

		if ((code0 | code1 | code2) == ObsidianGL::Geometry::Clipper::OUTCODE_INSIDE)
		{
			DispatchTriangle(p_clipPosition0, p_clipPosition1, p_clipPosition2, p_color0, p_color1, p_color2, p_textureCoordinate0, p_textureCoordinate1, p_textureCoordinate2);

			return;
		}

		if ((code0 & code1 & code2) != ObsidianGL::Geometry::Clipper::OUTCODE_INSIDE)
		{
			return;
		}

		ObsidianGL::Geometry::ClipVertex v0;
		v0.Position = p_clipPosition0; v0.Color = p_color0; v0.Normal = p_normal0; v0.TexCoord = p_textureCoordinate0;

		ObsidianGL::Geometry::ClipVertex v1;
		v1.Position = p_clipPosition1; v1.Color = p_color1; v1.Normal = p_normal1; v1.TexCoord = p_textureCoordinate1;

		ObsidianGL::Geometry::ClipVertex v2;
		v2.Position = p_clipPosition2; v2.Color = p_color2; v2.Normal = p_normal2; v2.TexCoord = p_textureCoordinate2;

		const bool hasProgram = (currentProgram != nullptr);
		const uint8_t varyingCount = hasProgram ? currentProgram->GetVaryingCount() : 0;

		ObsidianGL::Geometry::Clipper::ActiveVaryingCount = varyingCount;

		if (hasProgram)
		{
			for (uint8_t s = 0; s < varyingCount; ++s)
			{
				v0.Varyings[s] = currentVaryings.VertexData[0][s];
				v1.Varyings[s] = currentVaryings.VertexData[1][s];
				v2.Varyings[s] = currentVaryings.VertexData[2][s];
			}
		}

		ObsidianGL::Geometry::ClipPolygon clippedPolygon;

		if (!ObsidianGL::Geometry::Clipper::ClipTriangle(v0, v1, v2, clippedPolygon))
		{
			return;
		}

		for (uint8_t i = 1; i + 1 < clippedPolygon.VertexCount; ++i)
		{
			if (hasProgram)
			{
				const uint8_t varyingCount = currentProgram->GetVaryingCount();

				for (uint8_t s = 0; s < varyingCount; ++s)
				{
					currentVaryings.VertexData[0][s] = clippedPolygon.Vertices[0].Varyings[s];
					currentVaryings.VertexData[1][s] = clippedPolygon.Vertices[i].Varyings[s];
					currentVaryings.VertexData[2][s] = clippedPolygon.Vertices[i + 1].Varyings[s];
				}
			}

			DispatchTriangle(
				clippedPolygon.Vertices[0].Position,
				clippedPolygon.Vertices[i].Position,
				clippedPolygon.Vertices[i + 1].Position,
				clippedPolygon.Vertices[0].Color,
				clippedPolygon.Vertices[i].Color,
				clippedPolygon.Vertices[i + 1].Color,
				clippedPolygon.Vertices[0].TexCoord,
				clippedPolygon.Vertices[i].TexCoord,
				clippedPolygon.Vertices[i + 1].TexCoord
			);
		}
	}

	static std::vector<glm::vec4> clipPositions;

	static const ObsidianGL::Graphics::Texture* resolvedTextures[OGL_MAX_TEXTURE_UNITS];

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
		currentRenderContext.BoundTextureId = p_command.Textures[0];

		if (p_command.ViewportWidth > 0 && p_command.ViewportHeight > 0)
		{
			currentRenderContext.ViewportX = p_command.ViewportX;
			currentRenderContext.ViewportY = p_command.ViewportY;
			currentRenderContext.ViewportWidth = p_command.ViewportWidth;
			currentRenderContext.ViewportHeight = p_command.ViewportHeight;
		}

		uint8_t resolvedTextureCount = 0;

		if (p_command.ActiveProgram)
		{
			for (uint8_t i = 0; i < OGL_MAX_TEXTURE_UNITS; ++i)
			{
				if (p_command.Textures[i] > 0)
				{
					resolvedTextures[i] = textureManager.Get(p_command.Textures[i]);
					resolvedTextureCount = i + 1;
				}
				else
				{
					resolvedTextures[i] = nullptr;
				}
			}
		}

		static std::vector<ObsidianGL::PipelineVertex> indexedVertices;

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

			indexedVertices.clear();
			indexedVertices.reserve(indexCount);

			for (uint32_t i = 0; i < indexCount; ++i)
			{
				uint32_t idx = indices[i];

				if (idx < vertexCount)
				{
					indexedVertices.push_back(vertices[idx]);
				}
			}

			vertices = indexedVertices.data();
			vertexCount = static_cast<uint32_t>(indexedVertices.size());

			if (vertexCount == 0)
			{
				currentRenderContext.CurrentColorBuffer = savedColor;
				currentRenderContext.CurrentDepthBuffer = savedDepth;

				return;
			}
		}

		clipPositions.clear();
		clipPositions.reserve(vertexCount);

		static std::vector<glm::vec4> perVertextureVaryings;
		const bool hasProgram = (p_command.ActiveProgram != nullptr);
		const uint8_t varyingCount = hasProgram ? p_command.ActiveProgram->GetVaryingCount() : 0;

		if (hasProgram)
		{
			perVertextureVaryings.resize(vertexCount * varyingCount);

			ObsidianGL::Programs::VaryingStorage tempVaryings = {};
			ObsidianGL::Programs::ShaderContext context;

			context.Varyings = &tempVaryings;
			context.CurrentVertex = 0;
			context.Textures = resolvedTextures;
			context.TextureCount = resolvedTextureCount;

			for (uint32_t i = 0; i < vertexCount; ++i)
			{
				context.CurrentVertex = 0;

				glm::vec4 clipPosition = p_command.ActiveProgram->VertexShader(vertices[i], p_command.Uniforms, context);

				clipPositions.push_back(clipPosition);

				for (uint8_t s = 0; s < varyingCount; ++s)
				{
					perVertextureVaryings[i * varyingCount + s] = tempVaryings.VertexData[0][s];
				}
			}
		}
		else
		{
			const glm::mat4 mvp = p_command.FixedFunctionState.ProjectionMatrix * p_command.FixedFunctionState.ModelViewMatrix;

			for (uint32_t i = 0; i < vertexCount; ++i)
			{
				clipPositions.push_back(mvp * glm::vec4(vertices[i].Position, 1.0f));
			}
		}

		auto ProcessTriangle = [&](size_t index0, size_t index1, size_t index2)
			{
				if (hasProgram)
				{
					currentVaryings = ObsidianGL::Programs::VaryingStorage{};

					for (uint8_t s = 0; s < varyingCount; ++s)
					{
						currentVaryings.VertexData[0][s] = perVertextureVaryings[index0 * varyingCount + s];
						currentVaryings.VertexData[1][s] = perVertextureVaryings[index1 * varyingCount + s];
						currentVaryings.VertexData[2][s] = perVertextureVaryings[index2 * varyingCount + s];
					}

					currentProgram = p_command.ActiveProgram;
					currentUniforms = &p_command.Uniforms;
					currentResolvedTextures = resolvedTextures;
					currentResolvedTextureCount = resolvedTextureCount;
				}

				ClipAndRasterizeTriangle(
					clipPositions[index0], clipPositions[index1], clipPositions[index2],
					vertices[index0].Color, vertices[index1].Color, vertices[index2].Color,
					vertices[index0].Normal, vertices[index1].Normal, vertices[index2].Normal,
					vertices[index0].TexCoord, vertices[index1].TexCoord, vertices[index2].TexCoord
				);
			};

		auto ProcessLine = [&](size_t index0, size_t index1)
			{
				if (hasProgram)
				{
					currentProgram = p_command.ActiveProgram;
					currentUniforms = &p_command.Uniforms;
					currentResolvedTextures = resolvedTextures;
					currentResolvedTextureCount = resolvedTextureCount;
				}

				ObsidianGL::Geometry::ClipVertex cv0;
				cv0.Position = clipPositions[index0];
				cv0.Color = vertices[index0].Color;
				cv0.Normal = vertices[index0].Normal;
				cv0.TexCoord = vertices[index0].TexCoord;

				ObsidianGL::Geometry::ClipVertex cv1;
				cv1.Position = clipPositions[index1];
				cv1.Color = vertices[index1].Color;
				cv1.Normal = vertices[index1].Normal;
				cv1.TexCoord = vertices[index1].TexCoord;

				const uint8_t savedVaryingCount = ObsidianGL::Geometry::Clipper::ActiveVaryingCount;
				ObsidianGL::Geometry::Clipper::ActiveVaryingCount = 0;

				const bool clipped = ObsidianGL::Geometry::Clipper::ClipLine(cv0, cv1);

				ObsidianGL::Geometry::Clipper::ActiveVaryingCount = savedVaryingCount;

				if (!clipped)
				{
					return;
				}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
				if (tileRasterizerInstance.Initialized)
				{
					BinLinePrimitive(
						cv0.Position, cv1.Position,
						cv0.Color, cv1.Color,
						cv0.TexCoord, cv1.TexCoord);

					return;
				}
#endif

				RasterizeLine(
					cv0.Position, cv1.Position,
					cv0.Color, cv1.Color,
					cv0.TexCoord, cv1.TexCoord);
			};

		auto ProcessPoint = [&](size_t index0)
			{
				if (hasProgram)
				{
					currentProgram = p_command.ActiveProgram;
					currentUniforms = &p_command.Uniforms;
					currentResolvedTextures = resolvedTextures;
					currentResolvedTextureCount = resolvedTextureCount;
				}

				if (!ObsidianGL::Geometry::Clipper::ClipPoint(clipPositions[index0]))
				{
					return;
				}

#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
				if (tileRasterizerInstance.Initialized)
				{
					BinPointPrimitive(
						clipPositions[index0], vertices[index0].Color,
						vertices[index0].TexCoord, vertices[index0].TexCoord);

					return;
				}
#endif

				RasterizePoint(
					clipPositions[index0], vertices[index0].Color,
					vertices[index0].TexCoord, vertices[index0].TexCoord);
			};

		switch (p_command.Mode)
		{
		case OGL_TRIANGLES:
			for (size_t i = 0; i + 2 < vertexCount; i += 3)
			{
				ProcessTriangle(i, i + 1, i + 2);
			}
			break;

		case OGL_QUADS:
			for (size_t i = 0; i + 3 < vertexCount; i += 4)
			{
				ProcessTriangle(i, i + 1, i + 2);
				ProcessTriangle(i, i + 2, i + 3);
			}
			break;

		case OGL_TRIANGLE_STRIP:
			for (size_t i = 0; i + 2 < vertexCount; ++i)
			{
				if (i % 2 == 0)
				{
					ProcessTriangle(i, i + 1, i + 2);
				}
				else
				{
					ProcessTriangle(i + 1, i, i + 2);
				}
			}
			break;

		case OGL_TRIANGLE_FAN:
			for (size_t i = 1; i + 1 < vertexCount; ++i)
			{
				ProcessTriangle(0, i, i + 1);
			}
			break;

		case OGL_LINES:
			for (size_t i = 0; i + 1 < vertexCount; i += 2)
			{
				ProcessLine(i, i + 1);
			}
			break;

		case OGL_POINTS:
			for (size_t i = 0; i < vertexCount; ++i)
			{
				ProcessPoint(i);
			}
			break;

		default:
			for (size_t i = 0; i + 2 < vertexCount; i += 3)
			{
				ProcessTriangle(i, i + 1, i + 2);
			}
			break;
		}

		currentProgram = nullptr;
		currentUniforms = nullptr;
		currentResolvedTextures = nullptr;
		currentResolvedTextureCount = 0;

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

	void TileRasterizeCallback(const ObsidianGL::Rasterization::Tiling::BinnedPrimitive& p_primitive, const ObsidianGL::Rasterization::Tiling::ProgramContext* p_programContext, int32_t p_tileMinX, int32_t p_tileMinY, int32_t p_tileMaxX, int32_t p_tileMaxY)
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		tileClipActive = true;
		tileClipMinX = p_tileMinX;
		tileClipMinY = p_tileMinY;
		tileClipMaxX = p_tileMaxX;
		tileClipMaxY = p_tileMaxY;

		tileTextureOverride = p_primitive.Texture;
		tileDepthTestOverride = p_primitive.DepthTest;
		tileDepthWriteOverride = p_primitive.DepthWrite;
		tileBlendOverride = p_primitive.BlendEnabled;
		tileBlendSourceOverride = p_primitive.BlendSource;
		tileBlendDestinationOverride = p_primitive.BlendDestination;
		tileColorMaskROverride = p_primitive.ColorMaskR;
		tileColorMaskGOverride = p_primitive.ColorMaskG;
		tileColorMaskBOverride = p_primitive.ColorMaskB;
		tileColorMaskAOverride = p_primitive.ColorMaskA;

		tileProgramOverride = p_primitive.ActiveProgram;

		tileCullEnabledOverride = p_primitive.CullEnabled;
		tileCullFaceOverride = p_primitive.CullFace;
		tileFrontFaceOverride = p_primitive.FrontFace;
		tileDepthFuncOverride = p_primitive.DepthFunc;
		tileAlphaTestEnabledOverride = p_primitive.AlphaTestEnabled;
		tileAlphaFuncOverride = p_primitive.AlphaFunc;
		tileAlphaRefOverride = p_primitive.AlphaRef;

		if (p_programContext)
		{
			tileUniformsOverride = p_programContext->Uniforms;
			tileVaryingsOverride = p_programContext->Varyings;
			tileResolvedTexturesOverride = p_programContext->ResolvedTextures;
			tileResolvedTextureCountOverride = p_programContext->ResolvedTextureCount;
		}
		else
		{
			tileUniformsOverride = nullptr;
			tileResolvedTexturesOverride = nullptr;
			tileResolvedTextureCountOverride = 0;
		}

		switch (p_primitive.Type)
		{
		case ObsidianGL::Rasterization::Tiling::EPrimitiveType::TRIANGLE:
			RasterizeTriangle3D(
				p_primitive.ClipPos[0], p_primitive.ClipPos[1], p_primitive.ClipPos[2],
				p_primitive.Color[0], p_primitive.Color[1], p_primitive.Color[2],
				p_primitive.TexCoord[0], p_primitive.TexCoord[1], p_primitive.TexCoord[2]);
			break;

		case ObsidianGL::Rasterization::Tiling::EPrimitiveType::LINE:
			RasterizeLine(
				p_primitive.ClipPos[0], p_primitive.ClipPos[1],
				p_primitive.Color[0], p_primitive.Color[1],
				p_primitive.TexCoord[0], p_primitive.TexCoord[1]);
			break;

		case ObsidianGL::Rasterization::Tiling::EPrimitiveType::POINT:
			RasterizePoint(
				p_primitive.ClipPos[0], p_primitive.Color[0],
				p_primitive.TexCoord[0], p_primitive.TexCoord[1]);
			break;
		}

		tileProgramOverride = nullptr;
		tileUniformsOverride = nullptr;
		tileResolvedTexturesOverride = nullptr;
		tileResolvedTextureCountOverride = 0;
		tileClipActive = false;
#endif
	}

	void InternalEndFrame()
	{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
		if (tileRasterizerInstance.Initialized && currentRenderContext.CurrentColorBuffer)
		{
			tileRasterizerInstance.Flush(&TileRasterizeCallback, currentRenderContext.CurrentColorBuffer);
		}
#endif
	}

	void InternalSwapBuffers()
	{
		InternalEndFrame();

		std::swap(currentRenderContext.BackBuffer, currentRenderContext.FrontBuffer);

		currentRenderContext.CurrentColorBuffer = currentRenderContext.BackBuffer ? &currentRenderContext.BackBuffer->ColorBuffer : nullptr;
		currentRenderContext.CurrentDepthBuffer = currentRenderContext.BackBuffer ? &currentRenderContext.BackBuffer->DepthBuffer : nullptr;
	}
}

void ObsidianGL::Dispatch(const DrawCommand& p_command)
{
	ProcessDrawCommand(p_command);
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

void ObsidianGL::Shutdown()
{
#ifdef OBSIDIAN_USE_TILE_RASTERIZATION
	tileRasterizerInstance.Destroy();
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
			ProcessDrawCommand(record.Command);
			break;
		}
	}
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