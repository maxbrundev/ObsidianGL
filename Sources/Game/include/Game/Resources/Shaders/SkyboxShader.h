#pragma once

#include <glm/glm.hpp>

#include <ObsidianGL/PipelineVertex.h>
#include <ObsidianGL/Shading/Math.h>
#include <ObsidianGL/Shading/Sampler.h>

#include <OnyxRendering/Resources/AProgram.h>
#include <OnyxRendering/Data/EngineUBO.h>

namespace Game::Resources::Shaders
{
	class SkyboxShader : public OnyxRendering::Resources::AProgram<SkyboxShader, OnyxRendering::Data::EngineUBO>
	{
	public:
		struct Uniforms
		{
			ObsidianGL::Shading::SamplerCube Skybox;
		};

		template<typename T>
		struct Varyings
		{
			ObsidianGL::Shading::Vec3<T> Direction;
		};

		static glm::vec4 Vertex(const ObsidianGL::PipelineVertex& p_vertex, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, Varyings<float>& p_out)
		{
			p_out.Direction = ObsidianGL::Shading::Vec3<float>(p_vertex.Position);

			return p_ubo.Projection * p_ubo.View * p_ubo.Model * glm::vec4(p_vertex.Position, 1.0f);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec4<T> Fragment(const Varyings<T>& p_in, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo)
		{
			return p_uniforms.Skybox.Sample(p_in.Direction);
		}

		const std::vector<UniformDef>& GetUniformLayout() const override
		{
			static const std::vector<UniformDef> layout =
			{
				DefineUniform("uSkybox", &Uniforms::Skybox)
			};

			return layout;
		}
	};
}
