#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TShaderStage.h"

namespace OnyxRendering::RHI
{
	struct GLShaderStageContext
	{
		uint32_t ID = 0;
		OnyxRendering::Settings::EShaderType Type = OnyxRendering::Settings::EShaderType::VERTEX;
	};

	using GLShaderStage = TShaderStage<EBackendType::OpenGL, GLShaderStageContext>;
}
