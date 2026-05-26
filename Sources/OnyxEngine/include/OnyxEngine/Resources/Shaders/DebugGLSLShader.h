#pragma once

#include <string>
namespace OnyxEngine::Resources::Shaders
{
	inline const std::string& GetDebugVertexSource()
	{
		static const std::string source =
			"#version 330 core\n"
			"layout(location = 0) in vec3 aPosition;\n"
			"layout(location = 1) in vec4 aColor;\n"
			"layout(location = 2) in vec3 aNormal;\n"
			"layout(location = 3) in vec2 aTexCoord;\n"
			"\n"
			"uniform mat4 uMVP;\n"
			"\n"
			"out vec4 vColor;\n"
			"\n"
			"void main() {\n"
			"    gl_Position = uMVP * vec4(aPosition, 1.0);\n"
			"    vColor      = aColor;\n"
			"}\n";

		return source;
	}

	inline const std::string& GetDebugFragmentSource()
	{
		static const std::string source =
			"#version 330 core\n"
			"in  vec4 vColor;\n"
			"\n"
			"out vec4 FragColor;\n"
			"\n"
			"void main() {\n"
			"    FragColor = vColor;\n"
			"}\n";

		return source;
	}
}
