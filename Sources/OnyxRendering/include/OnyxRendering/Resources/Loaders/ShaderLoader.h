#pragma once

#include <string>

#include "OnyxRendering/Resources/GLShader.h"

namespace OnyxRendering::Resources::Loaders
{
	class ShaderLoader
	{
	public:
		ShaderLoader() = delete;

		static GLShader* CreateFromSource(const std::string& p_vertexSource, const std::string& p_fragmentSource);
		static GLShader* CreateFromFile(const std::string& p_filePath);
		static bool Destroy(GLShader*& p_shader);
	};
}
