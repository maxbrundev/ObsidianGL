#include "OnyxRendering/RHI/Software/SWShaderProgram.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWShaderProgram::TShaderProgram()
	: m_context{ .Shader = nullptr }
{
}

template<>
OnyxRendering::RHI::SWShaderProgram::~TShaderProgram()
{
}

template<>
void OnyxRendering::RHI::SWShaderProgram::Attach(const ShaderStageType& p_stage)
{
}

template<>
void OnyxRendering::RHI::SWShaderProgram::Detach(const ShaderStageType& p_stage)
{
}

template<>
void OnyxRendering::RHI::SWShaderProgram::DetachAll()
{
}

template<>
OnyxRendering::Settings::ShaderLinkingResult OnyxRendering::RHI::SWShaderProgram::Link()
{
	return OnyxRendering::Settings::ShaderLinkingResult{ .Success = (m_context.Shader != nullptr), .Log = {} };
}

template<>
void OnyxRendering::RHI::SWShaderProgram::Bind() const
{
}

template<>
void OnyxRendering::RHI::SWShaderProgram::Unbind() const
{
}

template<>
uint32_t OnyxRendering::RHI::SWShaderProgram::GetID() const
{
	return 0;
}

template<>
bool OnyxRendering::RHI::SWShaderProgram::IsValid() const
{
	return m_context.Shader != nullptr;
}

template<>
const OnyxRendering::Settings::UniformInfo* OnyxRendering::RHI::SWShaderProgram::GetUniformInfo(std::string_view p_name) const
{
	return nullptr;
}

template<>
const std::unordered_map<std::string, OnyxRendering::Settings::UniformInfo>& OnyxRendering::RHI::SWShaderProgram::GetUniforms() const
{
	static const std::unordered_map<std::string, OnyxRendering::Settings::UniformInfo> empty;

	return empty;
}

template<>
void OnyxRendering::RHI::SWShaderProgram::QueryUniforms()
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<float>(std::string_view p_name, const float& p_value)
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<int>(std::string_view p_name, const int& p_value)
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<glm::vec2>(std::string_view p_name, const glm::vec2& p_value)
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<glm::vec3>(std::string_view p_name, const glm::vec3& p_value)
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<glm::vec4>(std::string_view p_name, const glm::vec4& p_value)
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<glm::mat3>(std::string_view p_name, const glm::mat3& p_value)
{
}

template<>
template<>
void OnyxRendering::RHI::SWShaderProgram::SetUniform<glm::mat4>(std::string_view p_name, const glm::mat4& p_value)
{
}

template<>
template<>
float OnyxRendering::RHI::SWShaderProgram::GetUniform<float>(std::string_view p_name) const
{
	return 0.0f;
}

template<>
template<>
int OnyxRendering::RHI::SWShaderProgram::GetUniform<int>(std::string_view p_name) const
{
	return 0;
}

template<>
template<>
glm::vec2 OnyxRendering::RHI::SWShaderProgram::GetUniform<glm::vec2>(std::string_view p_name) const
{
	return glm::vec2(0.0f);
}

template<>
template<>
glm::vec3 OnyxRendering::RHI::SWShaderProgram::GetUniform<glm::vec3>(std::string_view p_name) const
{
	return glm::vec3(0.0f);
}

template<>
template<>
glm::vec4 OnyxRendering::RHI::SWShaderProgram::GetUniform<glm::vec4>(std::string_view p_name) const
{
	return glm::vec4(0.0f);
}

template<>
template<>
glm::mat3 OnyxRendering::RHI::SWShaderProgram::GetUniform<glm::mat3>(std::string_view p_name) const
{
	return glm::mat3(1.0f);
}

template<>
template<>
glm::mat4 OnyxRendering::RHI::SWShaderProgram::GetUniform<glm::mat4>(std::string_view p_name) const
{
	return glm::mat4(1.0f);
}
