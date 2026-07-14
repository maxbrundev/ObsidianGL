#pragma once

#include <any>
#include <string>

#include "OnyxRendering/Settings/EUniformType.h"

namespace OnyxRendering::Settings
{
	struct UniformInfo
	{
		EUniformType Type;
		std::string Name;
		std::any DefaultValue;
	};
}
