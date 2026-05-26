#pragma once

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>
#include <unordered_map>
#include <functional>

#include "OnyxEngine/RHI/Common/TShaderProgram.h"
#include "OnyxEngine/RHI/OpenGL/GLShaderStage.h"
#include "OnyxEngine/Rendering/Settings/EUniformType.h"
#include "OnyxEngine/Rendering/Settings/UniformInfo.h"

namespace OnyxEngine::RHI
{
	struct GLShaderProgramContext
	{
		const uint32_t ID = 0;
		std::unordered_map<std::string, uint32_t> UniformsLocationCache;
		std::unordered_map<std::string, Rendering::Settings::UniformInfo> Uniforms;
		std::vector<std::reference_wrapper<const GLShaderStage>> AttachedStages;

		int32_t GetUniformLocation(std::string_view p_name);
	};

	using GLShaderProgram = TShaderProgram<EBackendType::OpenGL, GLShaderProgramContext, GLShaderStageContext>;
}
