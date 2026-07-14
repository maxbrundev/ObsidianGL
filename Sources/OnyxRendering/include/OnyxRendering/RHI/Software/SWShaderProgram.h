#pragma once

#include <unordered_map>
#include <string>

#include "OnyxRendering/RHI/Common/TShaderProgram.h"
#include "OnyxRendering/RHI/Software/SWShaderStage.h"

namespace ObsidianGL::Shading { struct Shader; }

namespace OnyxRendering::RHI
{
	struct SWShaderProgramContext
	{
		const ObsidianGL::Shading::Shader* Shader = nullptr;
		std::unordered_map<std::string, int32_t> UniformSlotCache;
	};

	using SWShaderProgram = TShaderProgram<EBackendType::ObsidianGL, SWShaderProgramContext, SWShaderStageContext>;
}
