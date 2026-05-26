#pragma once

#include <glm/glm.hpp>

#include <OnyxEngine/Resources/IProgram.h>

namespace Game::Resources::Shaders
{
	class TerrainShader : public OnyxEngine::Resources::IProgram
	{
	public:
		static constexpr uint8_t U_MVP = 0;
		static constexpr uint8_t V_UV = 0;
		static constexpr uint8_t V_COLOR = 1;

		const std::vector<UniformDef>& GetUniformLayout() const override
		{
			static const std::vector<UniformDef> layout =
			{
				{ "uMVP", U_MVP, OnyxEngine::Rendering::Settings::EUniformType::MAT4, std::make_any<glm::mat4>(1.0f) }
			};

			return layout;
		}

		glm::vec4 VertexShader(const ObsidianGL::PipelineVertex& p_vertex, const ObsidianGL::UniformBlock& p_uniforms, ObsidianGL::Programs::ShaderContext& p_context) override
		{
			p_context.SetVarying(V_UV, glm::vec4(p_vertex.TexCoord, 0.0f, 0.0f));
			p_context.SetVarying(V_COLOR, p_vertex.Color);

			return p_uniforms.GetMat4(U_MVP) * glm::vec4(p_vertex.Position, 1.0f);
		}

		glm::vec4 FragmentShader(const ObsidianGL::UniformBlock& p_uniforms, ObsidianGL::Programs::ShaderContext& p_context) override
		{
			glm::vec2 uv = glm::vec2(p_context.GetVarying(V_UV));

			glm::vec4 color = p_context.GetVarying(V_COLOR);
			glm::vec4 texel = p_context.SampleTexture(0, uv);

			if (texel.a < 0.5f)
				return glm::vec4(0.0f, 0.0f, 0.0f, -1.0f);

			return glm::vec4(
				color.r * texel.r,
				color.g * texel.g,
				color.b * texel.b,
				color.a * texel.a
			);
		}

		uint8_t GetVaryingCount() const override
		{
			return 2;
		}
	};
}
