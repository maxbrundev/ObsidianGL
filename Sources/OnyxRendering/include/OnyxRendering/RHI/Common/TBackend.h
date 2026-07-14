#pragma once

#include <cstdint>
#include <string>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <glm/mat4x4.hpp>

#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Data/PipelineState.h"
#include "OnyxRendering/Settings/EBlendingFactor.h"
#include "OnyxRendering/Settings/EBlendingEquation.h"
#include "OnyxRendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxRendering/Settings/ECullFace.h"
#include "OnyxRendering/Settings/EFrontFace.h"
#include "OnyxRendering/Settings/EOperation.h"
#include "OnyxRendering/Settings/EPixelDataFormat.h"
#include "OnyxRendering/Settings/EPixelDataType.h"
#include "OnyxRendering/Settings/ERasterizationMode.h"
#include "OnyxRendering/Settings/EPrimitiveMode.h"
#include "OnyxRendering/Settings/ERenderingCapability.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class Context>
	class TBackend final
	{
	public:
		static constexpr EBackendType BackendType = Backend;

		TBackend() = default;
		~TBackend();

		OnyxRendering::Data::PipelineState Init(bool p_debug);
		void OnFrameCompleted();

		void Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer);
		void ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, OnyxRendering::Settings::EPixelDataFormat p_format, OnyxRendering::Settings::EPixelDataType p_type, void* p_data);
		void SetClearColor(float p_red, float p_green, float p_blue, float p_alpha);
		void SetViewport(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height);

		void DrawElements(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount);
		void DrawElementsInstanced(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount, uint32_t p_instances);
		void DrawArrays(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount);
		void DrawArraysInstanced(OnyxRendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount, uint32_t p_instances);

		void SetRasterizationMode(OnyxRendering::Settings::ERasterizationMode p_mode);
		void SetRasterizationLinesWidth(float p_width);
		void SetPointSize(float p_size);

		void SetCapability(OnyxRendering::Settings::ERenderingCapability p_capability, bool p_enable);
		bool GetCapability(OnyxRendering::Settings::ERenderingCapability p_capability) const;

		void SetDepthAlgorithm(OnyxRendering::Settings::EComparaisonAlgorithm p_algorithm);
		void SetDepthWriting(bool p_enable);
		void SetColorWriting(bool p_enableRed, bool p_enableGreen, bool p_enableBlue, bool p_enableAlpha);

		void SetAlphaAlgorithm(OnyxRendering::Settings::EComparaisonAlgorithm p_algorithm, float p_reference);

		void SetStencilAlgorithm(OnyxRendering::Settings::EComparaisonAlgorithm p_algorithm, int32_t p_reference, uint32_t p_mask);
		void SetStencilMask(uint32_t p_mask);
		void SetStencilOperations(OnyxRendering::Settings::EOperation p_stencilFail, OnyxRendering::Settings::EOperation p_depthFail, OnyxRendering::Settings::EOperation p_bothPass);

		void SetBlendingFunction(OnyxRendering::Settings::EBlendingFactor p_sourceFactor, OnyxRendering::Settings::EBlendingFactor p_destinationFactor);
		void SetBlendingEquation(OnyxRendering::Settings::EBlendingEquation p_equation);
		void SetCullFace(OnyxRendering::Settings::ECullFace p_cullFace);
		void SetFrontFace(OnyxRendering::Settings::EFrontFace p_frontFace);

		void SetShader(uint32_t p_programId);
		void SetVertexBuffer(uint32_t p_buffer);
		void SetIndexBuffer(uint32_t p_buffer);

		void SetUniform(uint8_t p_slot, int p_value);
		void SetUniform(uint8_t p_slot, float p_value);
		void SetUniform(uint8_t p_slot, const glm::vec2& p_value);
		void SetUniform(uint8_t p_slot, const glm::vec3& p_value);
		void SetUniform(uint8_t p_slot, const glm::vec4& p_value);
		void SetUniform(uint8_t p_slot, const glm::mat4& p_value);

		std::string GetVendor();
		std::string GetHardware();
		std::string GetVersion();
		std::string GetShadingLanguageVersion();

		Context& GetContext() { return m_context; }
		const Context& GetContext() const { return m_context; }

	private:
		Context m_context;
	};
}
