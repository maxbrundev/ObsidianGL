#pragma once

#include <cstddef>
#include <string>
#include <unordered_map>
#include <vector>

#include "OnyxRendering/Resources/AShader.h"
#include "OnyxRendering/Resources/IProgram.h"

namespace OnyxRendering
{
	class Driver;
}

namespace OnyxRendering::Resources
{
	template<typename T>
	concept DerivedFromIProgram = std::is_base_of_v<IProgram, T>;

	template<DerivedFromIProgram T>
	class Shader : public AShader
	{
	public:
		Shader(OnyxRendering::Driver& p_driver) : m_driver(p_driver)
		{
			m_program = new T();
			m_uniformBuffer.resize(m_program->GetUniformSize());
			QueryUniforms();
		}

		~Shader() override
		{
			delete m_program;
			m_program = nullptr;
		}

		void Bind() override;
		void Unbind() override;

		void QueryUniforms() override
		{
			Uniforms.clear();
			m_offsetsByName.clear();
			m_typesByName.clear();

			for (const auto& def : m_program->GetUniformLayout())
			{
				Uniforms.push_back({ def.Type, def.Name, def.DefaultValue });
				m_offsetsByName.emplace(def.Name, def.Offset);
				m_typesByName.emplace(def.Name, def.Type);
			}
		}

		void SetUniformInt(const std::string& p_name, int p_value) override;
		void SetUniformFloat(const std::string& p_name, float p_value) override;
		void SetUniformVec2(const std::string& p_name, const glm::vec2& p_value) override;
		void SetUniformVec3(const std::string& p_name, const glm::vec3& p_value) override;
		void SetUniformVec4(const std::string& p_name, const glm::vec4& p_value) override;
		void SetUniformMat3(const std::string& p_name, const glm::mat3& p_value) override;
		void SetUniformMat4(const std::string& p_name, const glm::mat4& p_value) override;

		T* GetTypedProgram() const { return m_program; }

	private:
		void Write(const std::string& p_name, const void* p_data, size_t p_size);

	private:
		OnyxRendering::Driver& m_driver;
		T* m_program = nullptr;
		std::vector<std::byte> m_uniformBuffer;
		std::unordered_map<std::string, uint32_t> m_offsetsByName;
		std::unordered_map<std::string, OnyxRendering::Settings::EUniformType> m_typesByName;
	};
}

#include "OnyxRendering/Resources/Shader.inl"
