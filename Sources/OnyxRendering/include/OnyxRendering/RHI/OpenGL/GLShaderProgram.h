#pragma once

#include <cstdint>
#include <string>
#include <string_view>
#include <vector>
#include <unordered_map>
#include <functional>

#include "OnyxRendering/RHI/Common/TShaderProgram.h"
#include "OnyxRendering/RHI/OpenGL/GLShaderStage.h"
#include "OnyxRendering/Settings/EUniformType.h"
#include "OnyxRendering/Settings/UniformInfo.h"

namespace OnyxRendering::RHI
{
	struct GLShaderProgramContext
	{
		const uint32_t ID = 0;
		std::unordered_map<std::string, uint32_t> UniformsLocationCache;
		std::unordered_map<std::string, OnyxRendering::Settings::UniformInfo> Uniforms;
		std::vector<std::reference_wrapper<const GLShaderStage>> AttachedStages;

		int32_t GetUniformLocation(std::string_view p_name);
	};

	using GLShaderProgram = TShaderProgram<EBackendType::OpenGL, GLShaderProgramContext, GLShaderStageContext>;
}
