#pragma once

#include "OnyxRendering/RHI/Common/TShaderStage.h"

namespace OnyxRendering::RHI
{
	struct SWShaderStageContext
	{
		OnyxRendering::Settings::EShaderType Type = OnyxRendering::Settings::EShaderType::VERTEX;
	};

	using SWShaderStage = TShaderStage<EBackendType::ObsidianGL, SWShaderStageContext>;
}
