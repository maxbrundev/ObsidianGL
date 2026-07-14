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

#include "Game/Resources/Shaders/PBRUtils.h"

namespace Game::Resources::Shaders
{
	class StandardShader : public OnyxRendering::Resources::AProgram<StandardShader, OnyxRendering::Data::EngineUBO, glm::mat4>
	{
	public:
		struct Uniforms
		{
			ObsidianGL::Shading::Sampler2D Diffuse;
			ObsidianGL::Shading::Sampler2D MetallicRoughness;
			ObsidianGL::Shading::Sampler2D Normal;
			ObsidianGL::Shading::Sampler2D Emissive;
			ObsidianGL::Shading::Sampler2D AmbientOcclusion;
			ObsidianGL::Shading::Sampler2D Mask;
			glm::vec3 Albedo = glm::vec3(1.0f);
			float Metallic = 1.0f;
			float Roughness = 1.0f;
			float NormalStrength = 1.0f;
			float EmissiveStrength = 0.0f;
			float AmbientStrength = 0.02f;
			float AlphaClippingThreshold = 0.0f;
		};

		template<typename T>
		struct Varyings
		{
			ObsidianGL::Shading::Vec3<T> FragPos;
			ObsidianGL::Shading::Vec3<T> Normal;
			ObsidianGL::Shading::Vec2<T> UV;
			ObsidianGL::Shading::Vec3<T> Tangent;
		};

		static glm::vec4 Vertex(const ObsidianGL::PipelineVertex& p_vertex, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, Varyings<float>& p_out)
		{
			const glm::mat4 model = p_ubo.Model;
			const glm::vec3 fragPosition = glm::vec3(model * glm::vec4(p_vertex.Position, 1.0f));
			const glm::mat3 normalMatrix = glm::transpose(glm::inverse(glm::mat3(model)));

			p_out.FragPos = ObsidianGL::Shading::Vec3<float>(fragPosition);
			p_out.Normal = ObsidianGL::Shading::Vec3<float>(glm::normalize(normalMatrix * p_vertex.Normal));
			p_out.UV = ObsidianGL::Shading::Vec2<float>(p_vertex.TexCoord.x, p_vertex.TexCoord.y);
			p_out.Tangent = ObsidianGL::Shading::Vec3<float>(glm::normalize(normalMatrix * p_vertex.Tangent));

			return p_ubo.Projection * p_ubo.View * glm::vec4(fragPosition, 1.0f);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec4<T> Fragment(const Varyings<T>& p_in, const Uniforms& p_uniforms, const OnyxRendering::Data::EngineUBO& p_ubo, ObsidianGL::Shading::Span<glm::mat4> p_lights)
		{
			using namespace ObsidianGL::Shading;

			const Vec2<T> uv = p_in.UV;
			const Vec3<T> normal = Normalize(p_in.Normal);
			const Vec3<T> tangent = Normalize(p_in.Tangent);

			const Vec4<T> diffuseSample = p_uniforms.Diffuse.Sample(uv);
			const Vec3<T> albedo = Pow(diffuseSample.RGB(), T(2.2f)) * Vec3<T>(p_uniforms.Albedo);
			const T alpha = diffuseSample.A() * p_uniforms.Mask.Sample(uv).R();

			const Vec4<T> metallicRoughnessSample = p_uniforms.MetallicRoughness.Sample(uv);
			const T metallic = Saturate(metallicRoughnessSample.B() * T(p_uniforms.Metallic));
			const T roughness = Clamp(metallicRoughnessSample.G() * T(p_uniforms.Roughness), T(0.04f), T(1.0f));

			const T ambientOcclusion = Saturate(p_uniforms.AmbientOcclusion.Sample(uv).R());

			const Vec3<T> surfaceNormal = PBRUtils::ApplyNormalMapping(p_uniforms.Normal, uv, normal, tangent, T(p_uniforms.NormalStrength));

			const Vec3<T> viewDirection = Normalize(Vec3<T>(p_ubo.ViewPos) - p_in.FragPos);

			Vec3<T> outgoingRadiance = Vec3<T>(T(0.0f));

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
					const Vec3<T> toLight = Vec3<T>(lightPosition) - p_in.FragPos;
					const T distance = Length(toLight);
					lightDirection = toLight / distance;

					const float constantTerm = light[0][3];
					const float linearTerm = light[1][3];
					const float quadraticTerm = light[2][3];
					attenuation = T(1.0f) / (T(constantTerm) + T(linearTerm) * distance + T(quadraticTerm) * distance * distance);
				}

				const Vec3<T> halfVector = Normalize(viewDirection + lightDirection);
				const Vec3<T> radiance = Vec3<T>(lightColor) * (T(intensity) * attenuation);

				outgoingRadiance += PBRUtils::CalculatePBRLighting(surfaceNormal, viewDirection, lightDirection, halfVector, albedo, metallic, roughness, radiance);
			}

			const Vec3<T> ambient = albedo * (T(p_uniforms.AmbientStrength) * ambientOcclusion);
			const Vec3<T> emissive = p_uniforms.Emissive.Sample(uv).RGB() * T(p_uniforms.EmissiveStrength);

			Vec3<T> color = ambient + outgoingRadiance + emissive;
			color = PBRUtils::ToneMapReinhard(color);
			color = PBRUtils::GammaCorrect(color);

			return Vec4<T>(color, AlphaClip(alpha, p_uniforms.AlphaClippingThreshold));
		}

		const std::vector<UniformDef>& GetUniformLayout() const override
		{
			static const std::vector<UniformDef> layout =
			{
				DefineUniform("uDiffuse", &Uniforms::Diffuse),
				DefineUniform("uMetallicRoughness", &Uniforms::MetallicRoughness),
				DefineUniform("uNormal", &Uniforms::Normal),
				DefineUniform("uEmissive", &Uniforms::Emissive),
				DefineUniform("uAmbientOcclusion", &Uniforms::AmbientOcclusion),
				DefineUniform("uMask", &Uniforms::Mask),
				DefineUniform("uAlbedo", &Uniforms::Albedo),
				DefineUniform("uMetallic", &Uniforms::Metallic),
				DefineUniform("uRoughness", &Uniforms::Roughness),
				DefineUniform("uNormalStrength", &Uniforms::NormalStrength),
				DefineUniform("uEmissiveStrength", &Uniforms::EmissiveStrength),
				DefineUniform("uAmbientStrength", &Uniforms::AmbientStrength),
				DefineUniform("uAlphaClippingThreshold", &Uniforms::AlphaClippingThreshold)
			};

			return layout;
		}
	};
}
