#include "OnyxRendering/Resources/GLShader.h"

void OnyxRendering::Resources::GLShader::Bind()
{
	m_program.Bind();
}

void OnyxRendering::Resources::GLShader::Unbind()
{
	m_program.Unbind();
}

void OnyxRendering::Resources::GLShader::QueryUniforms()
{
	m_program.QueryUniforms();

	Uniforms.clear();

	for (const auto& [name, info] : m_program.GetUniforms())
	{
		Uniforms.push_back(info);
	}
}

void OnyxRendering::Resources::GLShader::SetUniformInt(const std::string& p_name, int p_value)
{
	m_program.SetUniform<int>(p_name, p_value);
}

void OnyxRendering::Resources::GLShader::SetUniformFloat(const std::string& p_name, float p_value)
{
	m_program.SetUniform<float>(p_name, p_value);
}

void OnyxRendering::Resources::GLShader::SetUniformVec2(const std::string& p_name, const glm::vec2& p_value)
{
	m_program.SetUniform<glm::vec2>(p_name, p_value);
}

void OnyxRendering::Resources::GLShader::SetUniformVec3(const std::string& p_name, const glm::vec3& p_value)
{
	m_program.SetUniform<glm::vec3>(p_name, p_value);
}

void OnyxRendering::Resources::GLShader::SetUniformVec4(const std::string& p_name, const glm::vec4& p_value)
{
	m_program.SetUniform<glm::vec4>(p_name, p_value);
}

void OnyxRendering::Resources::GLShader::SetUniformMat4(const std::string& p_name, const glm::mat4& p_value)
{
	m_program.SetUniform<glm::mat4>(p_name, p_value);
}

void OnyxRendering::Resources::GLShader::SetUniformMat3(const std::string& p_name, const glm::mat3& p_value)
{
	m_program.SetUniform<glm::mat3>(p_name, p_value);
}
