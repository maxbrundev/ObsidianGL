#pragma once

#include "OnyxEngine/Resources/Shader.h"
#include "OnyxEngine/Rendering/Driver.h"

namespace OnyxEngine::Resources
{
	template<DerivedFromIProgram T>
	void Shader<T>::Bind()
	{
		m_driver.SetProgram(m_program);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::Unbind()
	{
		m_driver.SetProgram(nullptr);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformInt(const std::string& p_name, int p_value)
	{
		if (auto it = m_slotsByName.find(p_name); it != m_slotsByName.end())
			m_driver.SetUniform(it->second, p_value);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformFloat(const std::string& p_name, float p_value)
	{
		if (auto it = m_slotsByName.find(p_name); it != m_slotsByName.end())
			m_driver.SetUniform(it->second, p_value);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformVec2(const std::string& p_name, const glm::vec2& p_value)
	{
		if (auto it = m_slotsByName.find(p_name); it != m_slotsByName.end())
			m_driver.SetUniform(it->second, p_value);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformVec3(const std::string& p_name, const glm::vec3& p_value)
	{
		if (auto it = m_slotsByName.find(p_name); it != m_slotsByName.end())
			m_driver.SetUniform(it->second, p_value);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformVec4(const std::string& p_name, const glm::vec4& p_value)
	{
		if (auto it = m_slotsByName.find(p_name); it != m_slotsByName.end())
			m_driver.SetUniform(it->second, p_value);
	}

	template<DerivedFromIProgram T>
	void Shader<T>::SetUniformMat4(const std::string& p_name, const glm::mat4& p_value)
	{
		if (auto it = m_slotsByName.find(p_name); it != m_slotsByName.end())
			m_driver.SetUniform(it->second, p_value);
	}
}
