#pragma once

#include "OnyxEngine/RHI/Common/TShaderStage.h"

namespace OnyxEngine::RHI
{
	struct SWShaderStageContext
	{
		Rendering::Settings::EShaderType Type = Rendering::Settings::EShaderType::VERTEX;
	};

	using SWShaderStage = TShaderStage<EBackendType::ObsidianGL, SWShaderStageContext>;
}
