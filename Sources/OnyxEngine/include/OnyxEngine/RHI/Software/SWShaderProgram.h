#pragma once

#include <unordered_map>
#include <string>

#include "OnyxEngine/RHI/Common/TShaderProgram.h"
#include "OnyxEngine/RHI/Software/SWShaderStage.h"

namespace ObsidianGL::Programs { class Program; }

namespace OnyxEngine::RHI
{
	struct SWShaderProgramContext
	{
		ObsidianGL::Programs::Program* Program = nullptr;
		std::unordered_map<std::string, int32_t> UniformSlotCache;
	};

	using SWShaderProgram = TShaderProgram<EBackendType::ObsidianGL, SWShaderProgramContext, SWShaderStageContext>;
}
