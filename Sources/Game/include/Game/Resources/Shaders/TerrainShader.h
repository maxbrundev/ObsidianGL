#pragma once

#include <glm/glm.hpp>

#include <ObsidianGL/PipelineVertex.h>
#include <ObsidianGL/Shading/Math.h>
#include <ObsidianGL/Shading/Sampler.h>

#include <OnyxRendering/Resources/AProgram.h>
#include <OnyxRendering/Data/EngineUBO.h>

namespace Game::Resources::Shaders
{
	class TerrainShader : public OnyxRendering::Resources::AProgram<TerrainShader, OnyxRendering::Data::EngineUBO>
	{
	public:
		struct Uniforms
		{
			glm::mat4 MVP = glm::mat4(1.0f);
			ObsidianGL::Shading::Sampler2D Diffuse;
		};

		template<typename T>
		struct Varyings
		{
			ObsidianGL::Shading::Vec2<T> UV;
			ObsidianGL::Shading::Vec4<T> Color;
		};

		static glm::vec4 Vertex(const ObsidianGL::PipelineVertex& p_vertex, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, Varyings<float>& p_out)
		{
			p_out.UV = ObsidianGL::Shading::Vec2<float>(p_vertex.TexCoord.x, p_vertex.TexCoord.y);
			p_out.Color = ObsidianGL::Shading::Vec4<float>(p_vertex.Color);

			return p_uniforms.MVP * glm::vec4(p_vertex.Position, 1.0f);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec4<T> Fragment(const Varyings<T>& p_in, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo)
		{
			using namespace ObsidianGL::Shading;

			const Vec4<T> texel = p_uniforms.Diffuse.Sample(p_in.UV);

			const T keep = Step(0.5f, texel.W);

			const T red = p_in.Color.X * texel.X;
			const T green = p_in.Color.Y * texel.Y;
			const T blue = p_in.Color.Z * texel.Z;
			T alpha = p_in.Color.W * texel.W;

			alpha = alpha * keep - (T(1.0f) - keep);

			return Vec4<T>(red, green, blue, alpha);
		}

		const std::vector<UniformDef>& GetUniformLayout() const override
		{
			static const std::vector<UniformDef> layout =
			{
				DefineUniform("uMVP", &Uniforms::MVP),
				DefineUniform("uDiffuse", &Uniforms::Diffuse)
			};

			return layout;
		}
	};
}
