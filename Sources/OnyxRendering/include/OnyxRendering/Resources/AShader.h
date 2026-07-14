#pragma once

#include <concepts>
#include <string>
#include <vector>

#include <glm/glm.hpp>

#include "OnyxRendering/Settings/UniformInfo.h"

namespace OnyxRendering::Resources
{
	class AShader
	{
	public:
		AShader() = default;
		virtual ~AShader() = default;

		virtual void Bind() = 0;
		virtual void Unbind() = 0;

		virtual void QueryUniforms() = 0;

		virtual void SetUniformInt(const std::string& p_name, int p_value) = 0;
		virtual void SetUniformFloat(const std::string& p_name, float p_value) = 0;
		virtual void SetUniformVec2(const std::string& p_name, const glm::vec2& p_value) = 0;
		virtual void SetUniformVec3(const std::string& p_name, const glm::vec3& p_value) = 0;
		virtual void SetUniformVec4(const std::string& p_name, const glm::vec4& p_value) = 0;
		virtual void SetUniformMat4(const std::string& p_name, const glm::mat4& p_value) = 0;
		virtual void SetUniformMat3(const std::string& p_name, const glm::mat3& p_value) {}

		template<typename T>
		void SetUniform(const std::string& p_name, const T& p_value)
		{
			if constexpr (std::same_as<T, int>) SetUniformInt(p_name, p_value);
			else if constexpr (std::same_as<T, float>) SetUniformFloat(p_name, p_value);
			else if constexpr (std::same_as<T, glm::vec2>) SetUniformVec2(p_name, p_value);
			else if constexpr (std::same_as<T, glm::vec3>) SetUniformVec3(p_name, p_value);
			else if constexpr (std::same_as<T, glm::vec4>) SetUniformVec4(p_name, p_value);
			else if constexpr (std::same_as<T, glm::mat3>) SetUniformMat3(p_name, p_value);
			else if constexpr (std::same_as<T, glm::mat4>) SetUniformMat4(p_name, p_value);
		}

		const OnyxRendering::Settings::UniformInfo* GetUniformInfo(const std::string& p_name) const
		{
			for (const auto& uniform : Uniforms)
			{
				if (uniform.Name == p_name)
					return &uniform;
			}

			return nullptr;
		}

		bool HasUniform(const std::string& p_name) const
		{
			return GetUniformInfo(p_name) != nullptr;
		}

	public:
		std::vector<OnyxRendering::Settings::UniformInfo> Uniforms;
	};
}
