#pragma once

#include <any>
#include <string>
#include <vector>

#include <ObsidianGL/Shading/Shader.h>

#include "OnyxRendering/Settings/EUniformType.h"

namespace OnyxRendering::Resources
{
	class IProgram
	{
	public:
		struct UniformDef
		{
			std::string Name;
			uint32_t Offset;
			OnyxRendering::Settings::EUniformType Type;
			std::any DefaultValue = {};
		};

		virtual ~IProgram() = default;

		virtual const ObsidianGL::Shading::Shader& GetShader() const = 0;

		virtual const std::vector<UniformDef>& GetUniformLayout() const = 0;

		virtual uint32_t GetUniformSize() const = 0;
	};
}
