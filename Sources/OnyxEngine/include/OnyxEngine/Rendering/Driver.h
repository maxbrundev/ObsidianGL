#pragma once

#include <cstdint>
#include <string>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <glm/mat4x4.hpp>

namespace ObsidianGL { struct FixedFunctionState; }
namespace ObsidianGL::Programs { class Program; }

namespace OnyxEngine::Resources { class IMesh; }

#include "OnyxEngine/RHI/Backend.h"
#include "OnyxEngine/Rendering/Data/PipelineState.h"
#include "OnyxEngine/Rendering/Settings/DriverSettings.h"
#include "OnyxEngine/Rendering/Settings/EPixelDataFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelDataType.h"
#include "OnyxEngine/Rendering/Settings/EPrimitiveMode.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Rendering
{

	class ONYXENGINE_API Driver
	{
	public:
		Driver(const Settings::DriverSettings& p_driverSettings);
		~Driver();

		void OnFrameCompleted();

		void SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height);
		void Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer, const glm::vec4& p_color = glm::vec4(0.0f));
		void ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, Settings::EPixelDataFormat p_format, Settings::EPixelDataType p_type, void* p_data);

		void SetShader(uint32_t p_programId);
		void SetProgram(ObsidianGL::Programs::Program* p_program);
		void SetFixedFunction(const ObsidianGL::FixedFunctionState& p_state);

		void SetUniform(uint8_t p_slot, int p_value);
		void SetUniform(uint8_t p_slot, float p_value);
		void SetUniform(uint8_t p_slot, const glm::vec2& p_value);
		void SetUniform(uint8_t p_slot, const glm::vec3& p_value);
		void SetUniform(uint8_t p_slot, const glm::vec4& p_value);
		void SetUniform(uint8_t p_slot, const glm::mat4& p_value);

		void Draw(Data::PipelineState p_pso, const Resources::IMesh& p_mesh, Settings::EPrimitiveMode p_primitiveMode, uint32_t p_instances = 1);

		Data::PipelineState CreatePipelineState() const;

		std::string_view GetVendor() const { return m_vendor; }
		std::string_view GetHardware() const { return m_hardware; }
		std::string_view GetVersion() const { return m_version; }
		std::string_view GetShadingLanguageVersion() const { return m_shadingLanguageVersion; }

		static constexpr RHI::EBackendType GetBackend() { return RHI::Backend::BackendType; }

	private:
		void SetPipelineState(Data::PipelineState p_state, bool p_force = false);
		void ResetPipelineState();

	private:
		RHI::Backend m_backend;
		Data::PipelineState m_pipelineState;
		Data::PipelineState m_defaultPipelineState;
		std::string m_vendor;
		std::string m_hardware;
		std::string m_version;
		std::string m_shadingLanguageVersion;
	};
}
