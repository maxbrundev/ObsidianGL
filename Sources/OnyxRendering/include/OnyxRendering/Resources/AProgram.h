#pragma once

#include <type_traits>

#include <glm/glm.hpp>

#include <ObsidianGL/Shading/Sampler.h>

#include "OnyxRendering/Resources/IProgram.h"

namespace OnyxRendering::Resources
{
	template<typename T>
	struct UniformTypeOf;

	template<> struct UniformTypeOf<int> { static constexpr Settings::EUniformType Value = Settings::EUniformType::INT; };
	template<> struct UniformTypeOf<float> { static constexpr Settings::EUniformType Value = Settings::EUniformType::FLOAT; };
	template<> struct UniformTypeOf<glm::vec2> { static constexpr Settings::EUniformType Value = Settings::EUniformType::VEC2; };
	template<> struct UniformTypeOf<glm::vec3> { static constexpr Settings::EUniformType Value = Settings::EUniformType::VEC3; };
	template<> struct UniformTypeOf<glm::vec4> { static constexpr Settings::EUniformType Value = Settings::EUniformType::VEC4; };
	template<> struct UniformTypeOf<glm::mat2> { static constexpr Settings::EUniformType Value = Settings::EUniformType::MAT2; };
	template<> struct UniformTypeOf<glm::mat3> { static constexpr Settings::EUniformType Value = Settings::EUniformType::MAT3; };
	template<> struct UniformTypeOf<glm::mat4> { static constexpr Settings::EUniformType Value = Settings::EUniformType::MAT4; };
	template<> struct UniformTypeOf<ObsidianGL::Shading::Sampler2D> { static constexpr Settings::EUniformType Value = Settings::EUniformType::SAMPLER_2D; };
	template<> struct UniformTypeOf<ObsidianGL::Shading::SamplerCube> { static constexpr Settings::EUniformType Value = Settings::EUniformType::SAMPLER_CUBE; };

	template<typename Derived, typename UBO, typename SSBOElement = void>
	class AProgram : public IProgram
	{
	public:
		const ObsidianGL::Shading::Shader& GetShader() const override
		{
			static const ObsidianGL::Shading::Shader shader = ObsidianGL::Shading::MakeShader<Derived, UBO, SSBOElement>();

			return shader;
		}

		uint32_t GetUniformSize() const override
		{
			return sizeof(typename Derived::Uniforms);
		}

	protected:
		template<typename UniformsStruct, typename Member>
		UniformDef DefineUniform(const std::string& p_name, Member UniformsStruct::* p_member) const
		{
			const UniformsStruct defaults{};

			UniformDef definition;
			definition.Name = p_name;
			definition.Offset = static_cast<uint32_t>(reinterpret_cast<const char*>(&(defaults.*p_member)) - reinterpret_cast<const char*>(&defaults));
			definition.Type = UniformTypeOf<Member>::Value;

			if constexpr (!std::is_same_v<Member, ObsidianGL::Shading::Sampler2D> && !std::is_same_v<Member, ObsidianGL::Shading::SamplerCube>)
			{
				definition.DefaultValue = std::make_any<Member>(defaults.*p_member);
			}

			return definition;
		}
	};
}
