#pragma once

#include <string>

namespace OnyxEngine::Rendering::Settings
{
	struct ShaderCompilationResult
	{
		bool Success = false;
		std::string Log;
	};
}
