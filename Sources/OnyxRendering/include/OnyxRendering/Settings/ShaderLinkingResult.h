#pragma once

#include <string>

namespace OnyxRendering::Settings
{
	struct ShaderLinkingResult
	{
		const bool Success;
		const std::string Log;
	};
}
