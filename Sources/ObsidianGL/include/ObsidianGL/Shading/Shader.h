#pragma once

#include <cstdint>
#include <span>
#include <type_traits>

#include <glm/vec4.hpp>

#include "ObsidianGL/PipelineVertex.h"
#include "ObsidianGL/Shading/Math.h"

namespace ObsidianGL::Shading
{
	using VertexEntry = glm::vec4(*)(const void* p_attribs, const void* p_uniforms, const void* p_ubo, void* p_outVaryings);
	using FragmentScalarEntry = void(*)(const void* p_varyings, const void* p_uniforms, const void* p_ubo, const void* p_ssbo, uint32_t p_ssboCount, float* p_outRGBA);
	using FragmentSimdEntry = void(*)(const void* p_varyings, const void* p_uniforms, const void* p_ubo, const void* p_ssbo, uint32_t p_ssboCount, WideFloat* p_outRGBA);

	struct Shader
	{
		VertexEntry Vertex = nullptr;
		FragmentScalarEntry FragmentScalar = nullptr;
		FragmentSimdEntry FragmentSimd = nullptr;
		uint32_t VaryingFloatCount = 0;
		uint32_t UniformBytes = 0;
	};

	template<typename Program, typename UBO, typename SSBOElement = void>
	Shader MakeShader()
	{
		using Uniforms = typename Program::Uniforms;
		using VaryingsScalar = typename Program::template Varyings<float>;
		using VaryingsSimd = typename Program::template Varyings<WideFloat>;

		Shader shader;
		shader.VaryingFloatCount = sizeof(VaryingsScalar) / sizeof(float);
		shader.UniformBytes = sizeof(Uniforms);

		shader.Vertex = [](const void* p_attribs, const void* p_uniforms, const void* p_ubo, void* p_outVaryings)
		{
			return Program::Vertex(
				*static_cast<const PipelineVertex*>(p_attribs),
				*static_cast<const Uniforms*>(p_uniforms),
				*static_cast<const UBO*>(p_ubo),
				*static_cast<VaryingsScalar*>(p_outVaryings));
		};

		shader.FragmentScalar = [](const void* p_varyings, const void* p_uniforms, const void* p_ubo, const void* p_ssbo, uint32_t p_ssboCount, float* p_outRGBA)
		{
			Vec4<float> color;

			if constexpr (std::is_void_v<SSBOElement>)
			{
				color = Program::Fragment(
					*static_cast<const VaryingsScalar*>(p_varyings),
					*static_cast<const Uniforms*>(p_uniforms),
					*static_cast<const UBO*>(p_ubo));
			}
			else
			{
				color = Program::Fragment(
					*static_cast<const VaryingsScalar*>(p_varyings),
					*static_cast<const Uniforms*>(p_uniforms),
					*static_cast<const UBO*>(p_ubo),
					std::span<const SSBOElement>(static_cast<const SSBOElement*>(p_ssbo), p_ssboCount));
			}

			p_outRGBA[0] = color.X;
			p_outRGBA[1] = color.Y;
			p_outRGBA[2] = color.Z;
			p_outRGBA[3] = color.W;
		};

		shader.FragmentSimd = [](const void* p_varyings, const void* p_uniforms, const void* p_ubo, const void* p_ssbo, uint32_t p_ssboCount, WideFloat* p_outRGBA)
		{
			Vec4<WideFloat> color;

			if constexpr (std::is_void_v<SSBOElement>)
			{
				color = Program::Fragment(
					*static_cast<const VaryingsSimd*>(p_varyings),
					*static_cast<const Uniforms*>(p_uniforms),
					*static_cast<const UBO*>(p_ubo));
			}
			else
			{
				color = Program::Fragment(
					*static_cast<const VaryingsSimd*>(p_varyings),
					*static_cast<const Uniforms*>(p_uniforms),
					*static_cast<const UBO*>(p_ubo),
					std::span<const SSBOElement>(static_cast<const SSBOElement*>(p_ssbo), p_ssboCount));
			}

			p_outRGBA[0] = color.X;
			p_outRGBA[1] = color.Y;
			p_outRGBA[2] = color.Z;
			p_outRGBA[3] = color.W;
		};

		return shader;
	}
}
