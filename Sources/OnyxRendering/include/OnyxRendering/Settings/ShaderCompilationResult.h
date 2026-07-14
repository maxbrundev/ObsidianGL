#pragma once

#include <string>

namespace OnyxRendering::Settings
{
	struct ShaderCompilationResult
	{
		bool Success = false;
		std::string Log;
	};
}
