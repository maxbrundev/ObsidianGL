#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TShaderStage.h"

namespace OnyxEngine::RHI
{
	struct GLShaderStageContext
	{
		uint32_t ID = 0;
		Rendering::Settings::EShaderType Type = Rendering::Settings::EShaderType::VERTEX;
	};

	using GLShaderStage = TShaderStage<EBackendType::OpenGL, GLShaderStageContext>;
}
