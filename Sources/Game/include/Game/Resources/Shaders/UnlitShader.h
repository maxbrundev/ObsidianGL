#pragma once

#include <glm/glm.hpp>

#include <ObsidianGL/PipelineVertex.h>
#include <ObsidianGL/Shading/Math.h>
#include <ObsidianGL/Shading/Sampler.h>

#include <OnyxRendering/Resources/AProgram.h>
#include <OnyxRendering/Data/EngineUBO.h>

namespace Game::Resources::Shaders
{
	class UnlitShader : public OnyxRendering::Resources::AProgram<UnlitShader, OnyxRendering::Data::EngineUBO>
	{
	public:
		struct Uniforms
		{
			ObsidianGL::Shading::Sampler2D Diffuse;
			glm::vec3 DiffuseColor = glm::vec3(1.0f);
			float AlphaClippingThreshold = 0.0f;
		};

		template<typename T>
		struct Varyings
		{
			ObsidianGL::Shading::Vec2<T> UV;
		};

		static glm::vec4 Vertex(const ObsidianGL::PipelineVertex& p_vertex, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, Varyings<float>& p_out)
		{
			p_out.UV = ObsidianGL::Shading::Vec2<float>(p_vertex.TexCoord.x, p_vertex.TexCoord.y);

			return p_ubo.Projection * p_ubo.View * p_ubo.Model * glm::vec4(p_vertex.Position, 1.0f);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec4<T> Fragment(const Varyings<T>& p_in, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo)
		{
			using namespace ObsidianGL::Shading;

			const Vec4<T> texel = p_uniforms.Diffuse.Sample(p_in.UV);

			return Vec4<T>(
				texel.X * p_uniforms.DiffuseColor.r,
				texel.Y * p_uniforms.DiffuseColor.g,
				texel.Z * p_uniforms.DiffuseColor.b,
				AlphaClip(texel.W, p_uniforms.AlphaClippingThreshold));
		}

		const std::vector<UniformDef>& GetUniformLayout() const override
		{
			static const std::vector<UniformDef> layout =
			{
				DefineUniform("uDiffuse", &Uniforms::Diffuse),
				DefineUniform("uDiffuseColor", &Uniforms::DiffuseColor),
				DefineUniform("uAlphaClippingThreshold", &Uniforms::AlphaClippingThreshold)
			};

			return layout;
		}
	};
}
