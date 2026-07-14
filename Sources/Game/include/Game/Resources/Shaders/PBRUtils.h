#pragma once

#include <ObsidianGL/Shading/Math.h>
#include <ObsidianGL/Shading/Sampler.h>

namespace Game::Resources::Shaders
{
	class PBRUtils
	{
	public:
		static constexpr float PI = 3.14159265358979323846f;
		static constexpr float EPSILON = 1e-6f;

		template<typename T>
		static T DistributionGGX(const ObsidianGL::Shading::Vec3<T>& p_surfaceNormal, const ObsidianGL::Shading::Vec3<T>& p_halfVector, T p_roughness)
		{
			using namespace ObsidianGL::Shading;

			const T alphaRoughness = p_roughness * p_roughness;
			const T alphaSquared = alphaRoughness * alphaRoughness;
			const T normalDotHalf = Max(Dot(p_surfaceNormal, p_halfVector), T(0.0f));
			const T normalDotHalfSquared = normalDotHalf * normalDotHalf;

			T denominator = normalDotHalfSquared * (alphaSquared - T(1.0f)) + T(1.0f);
			denominator = T(PI) * denominator * denominator;

			return alphaSquared / Max(denominator, T(EPSILON));
		}

		template<typename T>
		static T GeometrySchlickGGX(T p_normalDotView, T p_roughness)
		{
			using namespace ObsidianGL::Shading;

			const T remappedRoughness = p_roughness + T(1.0f);
			const T geometryFactor = (remappedRoughness * remappedRoughness) * T(1.0f / 8.0f);

			const T denominator = p_normalDotView * (T(1.0f) - geometryFactor) + geometryFactor;

			return p_normalDotView / Max(denominator, T(EPSILON));
		}

		template<typename T>
		static T GeometrySmith(const ObsidianGL::Shading::Vec3<T>& p_surfaceNormal, const ObsidianGL::Shading::Vec3<T>& p_viewDirection, const ObsidianGL::Shading::Vec3<T>& p_lightDirection, T p_roughness)
		{
			using namespace ObsidianGL::Shading;

			const T normalDotView = Max(Dot(p_surfaceNormal, p_viewDirection), T(0.0f));
			const T normalDotLight = Max(Dot(p_surfaceNormal, p_lightDirection), T(0.0f));

			return GeometrySchlickGGX(normalDotLight, p_roughness) * GeometrySchlickGGX(normalDotView, p_roughness);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec3<T> FresnelSchlick(T p_cosAngle, const ObsidianGL::Shading::Vec3<T>& p_baseReflectance)
		{
			using namespace ObsidianGL::Shading;

			const T factor = Pow(Saturate(T(1.0f) - p_cosAngle), T(5.0f));

			return p_baseReflectance + (Vec3<T>(T(1.0f)) - p_baseReflectance) * factor;
		}

		template<typename T>
		static ObsidianGL::Shading::Vec3<T> ApplyNormalMapping(const ObsidianGL::Shading::Sampler2D& p_normalMap, ObsidianGL::Shading::Vec2<T> p_uv, ObsidianGL::Shading::Vec3<T> p_surfaceNormal, ObsidianGL::Shading::Vec3<T> p_tangent, T p_normalStrength)
		{
			using namespace ObsidianGL::Shading;

			const Vec3<T> normalMapRGB = p_normalMap.Sample(p_uv).RGB();

			Vec3<T> tangentSpace = normalMapRGB * T(2.0f) - Vec3<T>(T(1.0f));

			tangentSpace.X = tangentSpace.X * p_normalStrength;
			tangentSpace.Y = tangentSpace.Y * p_normalStrength;

			const T xyLengthSquared = tangentSpace.X * tangentSpace.X + tangentSpace.Y * tangentSpace.Y;
			tangentSpace.Z = Sqrt(Max(T(1.0f) - xyLengthSquared, T(0.0f)));

			tangentSpace = Normalize(tangentSpace);

			const Vec3<T> orthogonalTangent = Normalize(p_tangent - p_surfaceNormal * Dot(p_tangent, p_surfaceNormal));
			const Vec3<T> bitangent = Normalize(Cross(p_surfaceNormal, orthogonalTangent));

			const Vec3<T> worldNormal = orthogonalTangent * tangentSpace.X + bitangent * tangentSpace.Y + p_surfaceNormal * tangentSpace.Z;

			return Normalize(worldNormal);
		}

		template<typename T>
		static ObsidianGL::Shading::Vec3<T> CalculatePBRLighting(const ObsidianGL::Shading::Vec3<T>& p_surfaceNormal, const ObsidianGL::Shading::Vec3<T>& p_viewDirection, const ObsidianGL::Shading::Vec3<T>& p_lightDirection, const ObsidianGL::Shading::Vec3<T>& p_halfVector, const ObsidianGL::Shading::Vec3<T>& p_albedo, T p_metallic, T p_roughness, const ObsidianGL::Shading::Vec3<T>& p_radiance)
		{
			using namespace ObsidianGL::Shading;

			const Vec3<T> baseReflectance = Mix(Vec3<T>(T(0.04f)), p_albedo, p_metallic);

			const T normalDistribution = DistributionGGX(p_surfaceNormal, p_halfVector, p_roughness);
			const T geometryTerm = GeometrySmith(p_surfaceNormal, p_viewDirection, p_lightDirection, p_roughness);
			const Vec3<T> fresnelTerm = FresnelSchlick(Max(Dot(p_halfVector, p_viewDirection), T(0.0f)), baseReflectance);

			const Vec3<T> numerator = fresnelTerm * (normalDistribution * geometryTerm);
			const T denominator = T(4.0f) * Max(Dot(p_surfaceNormal, p_viewDirection), T(0.0f)) * Max(Dot(p_surfaceNormal, p_lightDirection), T(0.0f)) + T(EPSILON);
			const Vec3<T> specularContribution = numerator / denominator;

			const Vec3<T> diffuseRatio = (Vec3<T>(T(1.0f)) - fresnelTerm) * (T(1.0f) - p_metallic);

			const T normalDotLight = Max(Dot(p_surfaceNormal, p_lightDirection), T(0.0f));

			return (diffuseRatio * p_albedo / T(PI) + specularContribution) * p_radiance * normalDotLight;
		}

		template<typename T>
		static ObsidianGL::Shading::Vec3<T> ToneMapReinhard(const ObsidianGL::Shading::Vec3<T>& p_color)
		{
			return { p_color.X / (p_color.X + T(1.0f)), p_color.Y / (p_color.Y + T(1.0f)), p_color.Z / (p_color.Z + T(1.0f)) };
		}

		template<typename T>
		static ObsidianGL::Shading::Vec3<T> GammaCorrect(const ObsidianGL::Shading::Vec3<T>& p_color)
		{
			return ObsidianGL::Shading::Pow(p_color, T(1.0f / 2.2f));
		}
	};
}
