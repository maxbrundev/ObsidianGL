#pragma once

#include <bit>

#include <glm/glm.hpp>

#include <ObsidianGL/PipelineVertex.h>
#include <ObsidianGL/Shading/Math.h>
#include <ObsidianGL/Shading/Sampler.h>
#include <ObsidianGL/Shading/Span.h>

#include <OnyxRendering/Resources/AProgram.h>
#include <OnyxRendering/Data/EngineUBO.h>
#include <OnyxRendering/Data/Color.h>

namespace Game::Resources::Shaders
{
	class LambertShader : public OnyxRendering::Resources::AProgram<LambertShader, OnyxRendering::Data::EngineUBO, glm::mat4>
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
			ObsidianGL::Shading::Vec3<T> WorldPos;
			ObsidianGL::Shading::Vec3<T> Normal;
			ObsidianGL::Shading::Vec2<T> UV;
		};

		static glm::vec4 Vertex(const ObsidianGL::PipelineVertex& p_vertex, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, Varyings<float>& p_out)
		{
			const glm::mat4 model = p_ubo.Model;
			const glm::vec4 worldPosition = model * glm::vec4(p_vertex.Position, 1.0f);
			const glm::vec3 worldNormal = glm::normalize(glm::transpose(glm::inverse(glm::mat3(model))) * p_vertex.Normal);

			p_out.WorldPos = ObsidianGL::Shading::Vec3<float>(glm::vec3(worldPosition));
			p_out.Normal = ObsidianGL::Shading::Vec3<float>(worldNormal);
			p_out.UV = ObsidianGL::Shading::Vec2<float>(p_vertex.TexCoord.x, p_vertex.TexCoord.y);

			return p_ubo.Projection * p_ubo.View * worldPosition;
		}

		template<typename T>
		static ObsidianGL::Shading::Vec4<T> Fragment(const Varyings<T>& p_in, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, ObsidianGL::Shading::Span<glm::mat4> p_lights)
		{
			using namespace ObsidianGL::Shading;

			const Vec3<T> normal = Normalize(p_in.Normal);
			const Vec4<T> texel = p_uniforms.Diffuse.Sample(p_in.UV);
			const Vec3<T> albedo = texel.RGB() * Vec3<T>(p_uniforms.DiffuseColor);

			Vec3<T> lighting = Vec3<T>(T(0.1f));

			for (size_t i = 0; i < p_lights.Size(); ++i)
			{
				const glm::mat4& light = p_lights[i];

				const int type = static_cast<int>(light[3][0]);
				const float intensity = light[3][3];
				const glm::vec3 lightColor = OnyxRendering::Data::Color(std::bit_cast<uint32_t>(light[2][0])).GetNormalizedVec3();

				Vec3<T> lightDirection;
				T attenuation = T(1.0f);

				if (type == 0)
				{
					lightDirection = Normalize(Vec3<T>(-glm::vec3(light[1])));
				}
				else
				{
					const glm::vec3 lightPosition = glm::vec3(light[0]);
					const Vec3<T> toLight = Vec3<T>(lightPosition) - p_in.WorldPos;
					const T distance = Length(toLight);
					lightDirection = toLight / distance;

					const float constantTerm = light[0][3];
					const float linearTerm = light[1][3];
					const float quadraticTerm = light[2][3];
					attenuation = T(1.0f) / (T(constantTerm) + T(linearTerm) * distance + T(quadraticTerm) * distance * distance);
				}

				const T diffuse = Max(Dot(normal, lightDirection), T(0.0f));
				lighting += Vec3<T>(lightColor) * (diffuse * T(intensity) * attenuation);
			}

			return Vec4<T>(albedo * lighting, AlphaClip(texel.W, p_uniforms.AlphaClippingThreshold));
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
