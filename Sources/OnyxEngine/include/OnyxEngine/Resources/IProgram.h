#pragma once

#include <any>
#include <string>
#include <vector>

#include <ObsidianGL/Programs/Program.h>

#include "OnyxEngine/Rendering/Settings/EUniformType.h"

namespace OnyxEngine::Resources
{
	class IProgram : public ObsidianGL::Programs::Program
	{
	public:
		struct UniformDef
		{
			std::string Name;
			uint8_t Slot;
			Rendering::Settings::EUniformType Type;
			std::any DefaultValue = {};
		};

		virtual const std::vector<UniformDef>& GetUniformLayout() const
		{
			static const std::vector<UniformDef> empty;

			return empty;
		}
	};
}
