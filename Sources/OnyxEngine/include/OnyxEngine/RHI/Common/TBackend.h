#pragma once

#include <cstdint>
#include <string>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <glm/mat4x4.hpp>

#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Data/PipelineState.h"
#include "OnyxEngine/Rendering/Settings/EBlendingFactor.h"
#include "OnyxEngine/Rendering/Settings/EBlendingEquation.h"
#include "OnyxEngine/Rendering/Settings/EComparaisonAlgorithm.h"
#include "OnyxEngine/Rendering/Settings/ECullFace.h"
#include "OnyxEngine/Rendering/Settings/EFrontFace.h"
#include "OnyxEngine/Rendering/Settings/EOperation.h"
#include "OnyxEngine/Rendering/Settings/EPixelDataFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelDataType.h"
#include "OnyxEngine/Rendering/Settings/ERasterizationMode.h"
#include "OnyxEngine/Rendering/Settings/EPrimitiveMode.h"
#include "OnyxEngine/Rendering/Settings/ERenderingCapability.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class Context>
	class TBackend final
	{
	public:
		static constexpr EBackendType BackendType = Backend;

		TBackend() = default;
		~TBackend();

		Rendering::Data::PipelineState Init(bool p_debug);
		void OnFrameCompleted();

		void Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer);
		void ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, Rendering::Settings::EPixelDataFormat p_format, Rendering::Settings::EPixelDataType p_type, void* p_data);
		void SetClearColor(float p_red, float p_green, float p_blue, float p_alpha);
		void SetViewport(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height);

		void DrawElements(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount);
		void DrawElementsInstanced(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount, uint32_t p_instances);
		void DrawArrays(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount);
		void DrawArraysInstanced(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount, uint32_t p_instances);

		void SetRasterizationMode(Rendering::Settings::ERasterizationMode p_mode);
		void SetRasterizationLinesWidth(float p_width);
		void SetPointSize(float p_size);

		void SetCapability(Rendering::Settings::ERenderingCapability p_capability, bool p_enable);
		bool GetCapability(Rendering::Settings::ERenderingCapability p_capability) const;

		void SetDepthAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm);
		void SetDepthWriting(bool p_enable);
		void SetColorWriting(bool p_enableRed, bool p_enableGreen, bool p_enableBlue, bool p_enableAlpha);

		void SetAlphaAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm, float p_reference);

		void SetStencilAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm, int32_t p_reference, uint32_t p_mask);
		void SetStencilMask(uint32_t p_mask);
		void SetStencilOperations(Rendering::Settings::EOperation p_stencilFail, Rendering::Settings::EOperation p_depthFail, Rendering::Settings::EOperation p_bothPass);

		void SetBlendingFunction(Rendering::Settings::EBlendingFactor p_sourceFactor, Rendering::Settings::EBlendingFactor p_destinationFactor);
		void SetBlendingEquation(Rendering::Settings::EBlendingEquation p_equation);
		void SetCullFace(Rendering::Settings::ECullFace p_cullFace);
		void SetFrontFace(Rendering::Settings::EFrontFace p_frontFace);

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
