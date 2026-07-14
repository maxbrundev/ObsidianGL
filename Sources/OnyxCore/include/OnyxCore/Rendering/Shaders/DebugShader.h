#pragma once

#include <glm/glm.hpp>

#include <ObsidianGL/PipelineVertex.h>
#include <ObsidianGL/Shading/Math.h>

#include <OnyxRendering/Resources/AProgram.h>
#include <OnyxRendering/Data/EngineUBO.h>

namespace OnyxCore::Rendering::Shaders
{
	class DebugShader : public OnyxRendering::Resources::AProgram<DebugShader, OnyxRendering::Data::EngineUBO>
	{
	public:
		struct Uniforms
		{
			glm::mat4 MVP = glm::mat4(1.0f);
		};

		template<typename T>
		struct Varyings
		{
			ObsidianGL::Shading::Vec4<T> Color;
		};

		static glm::vec4 Vertex(const ObsidianGL::PipelineVertex& p_vertex, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, Varyings<float>& p_out)
		{
			p_out.Color = ObsidianGL::Shading::Vec4<float>(p_vertex.Color);

			return p_uniforms.MVP * glm::vec4(p_vertex.Position, 1.0f);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec4<T> Fragment(const Varyings<T>& p_in, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo)
		{
			return p_in.Color;
		}

		const std::vector<UniformDef>& GetUniformLayout() const override
		{
			static const std::vector<UniformDef> layout =
			{
				DefineUniform("uMVP", &Uniforms::MVP)
			};

			return layout;
		}
	};
}
