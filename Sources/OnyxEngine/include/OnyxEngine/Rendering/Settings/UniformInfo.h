#pragma once

#include <any>
#include <string>

#include "OnyxEngine/Rendering/Settings/EUniformType.h"

namespace OnyxEngine::Rendering::Settings
{
	struct UniformInfo
	{
		EUniformType Type;
		std::string Name;
		std::any DefaultValue;
	};
}
