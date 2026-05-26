#pragma once

#include <string>

namespace OnyxEngine::Rendering::Settings
{
	struct ShaderLinkingResult
	{
		const bool Success;
		const std::string Log;
	};
}
