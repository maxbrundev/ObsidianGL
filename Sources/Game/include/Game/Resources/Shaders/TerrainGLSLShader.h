#pragma once

#include <string>

namespace Game::Resources::Shaders
{
	inline const std::string& GetTerrainVertexSource()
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
			"out vec2 vTexCoord;\n"
			"out vec4 vColor;\n"
			"\n"
			"void main() {\n"
			"    gl_Position = uMVP * vec4(aPosition, 1.0);\n"
			"    vTexCoord   = aTexCoord;\n"
			"    vColor      = aColor;\n"
			"}\n";

		return source;
	}

	inline const std::string& GetTerrainFragmentSource()
	{
		static const std::string source =
			"#version 330 core\n"
			"in  vec2 vTexCoord;\n"
			"in  vec4 vColor;\n"
			"\n"
			"uniform sampler2D uTexture;\n"
			"\n"
			"out vec4 FragColor;\n"
			"\n"
			"void main() {\n"
			"    vec4 texel = texture(uTexture, vTexCoord);\n"
			"    if (texel.a < 0.5) discard;\n"
			"    FragColor = vColor * texel;\n"
			"}\n";

		return source;
	}
}
