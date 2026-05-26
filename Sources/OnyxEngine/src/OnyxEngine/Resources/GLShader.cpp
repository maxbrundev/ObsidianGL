#include "OnyxEngine/Resources/GLShader.h"

void OnyxEngine::Resources::GLShader::Bind()
{
	m_program.Bind();
}

void OnyxEngine::Resources::GLShader::Unbind()
{
	m_program.Unbind();
}

void OnyxEngine::Resources::GLShader::QueryUniforms()
{
	m_program.QueryUniforms();

	Uniforms.clear();

	for (const auto& [name, info] : m_program.GetUniforms())
	{
		Uniforms.push_back(info);
	}
}

void OnyxEngine::Resources::GLShader::SetUniformInt(const std::string& p_name, int p_value)
{
	m_program.SetUniform<int>(p_name, p_value);
}

void OnyxEngine::Resources::GLShader::SetUniformFloat(const std::string& p_name, float p_value)
{
	m_program.SetUniform<float>(p_name, p_value);
}

void OnyxEngine::Resources::GLShader::SetUniformVec2(const std::string& p_name, const glm::vec2& p_value)
{
	m_program.SetUniform<glm::vec2>(p_name, p_value);
}

void OnyxEngine::Resources::GLShader::SetUniformVec3(const std::string& p_name, const glm::vec3& p_value)
{
	m_program.SetUniform<glm::vec3>(p_name, p_value);
}

void OnyxEngine::Resources::GLShader::SetUniformVec4(const std::string& p_name, const glm::vec4& p_value)
{
	m_program.SetUniform<glm::vec4>(p_name, p_value);
}

void OnyxEngine::Resources::GLShader::SetUniformMat4(const std::string& p_name, const glm::mat4& p_value)
{
	m_program.SetUniform<glm::mat4>(p_name, p_value);
}
