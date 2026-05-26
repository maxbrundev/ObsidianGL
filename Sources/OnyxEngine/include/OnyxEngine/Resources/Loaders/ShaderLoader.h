#pragma once

#include <string>

#include "OnyxEngine/Resources/GLShader.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources::Loaders
{
	class ONYXENGINE_API ShaderLoader
	{
	public:
		ShaderLoader() = delete;

		static GLShader* CreateFromSource(const std::string& p_vertexSource, const std::string& p_fragmentSource);
		static bool Destroy(GLShader*& p_shader);
	};
}
