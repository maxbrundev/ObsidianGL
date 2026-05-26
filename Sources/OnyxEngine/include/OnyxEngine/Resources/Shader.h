#pragma once

#include <string>
#include <unordered_map>

#include "OnyxEngine/Resources/AShader.h"
#include "OnyxEngine/Resources/IProgram.h"

namespace OnyxEngine::Rendering
{
	class Driver;
}

namespace OnyxEngine::Resources
{
	template<typename T>
	concept DerivedFromIProgram = std::is_base_of_v<IProgram, T>;

	template<DerivedFromIProgram T>
	class Shader : public AShader
	{
	public:
		Shader(Rendering::Driver& p_driver) : m_driver(p_driver)
		{
			m_program = new T();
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
			m_slotsByName.clear();

			for (const auto& def : m_program->GetUniformLayout())
			{
				Uniforms.push_back({ def.Type, def.Name, def.DefaultValue });
				m_slotsByName.emplace(def.Name, def.Slot);
			}
		}

		void SetUniformInt(const std::string& p_name, int p_value) override;
		void SetUniformFloat(const std::string& p_name, float p_value) override;
		void SetUniformVec2(const std::string& p_name, const glm::vec2& p_value) override;
		void SetUniformVec3(const std::string& p_name, const glm::vec3& p_value) override;
		void SetUniformVec4(const std::string& p_name, const glm::vec4& p_value) override;
		void SetUniformMat4(const std::string& p_name, const glm::mat4& p_value) override;

		T* GetTypedProgram() const { return m_program; }
		ObsidianGL::Programs::Program* GetProgram() const { return m_program; }

	private:
		Rendering::Driver& m_driver;
		T* m_program = nullptr;
		std::unordered_map<std::string, uint8_t> m_slotsByName;
	};
}
