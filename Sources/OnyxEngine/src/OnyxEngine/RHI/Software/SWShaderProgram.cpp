#include <ObsidianGL/Programs/Program.h>

#include "OnyxEngine/RHI/Software/SWShaderProgram.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::SWShaderProgram::TShaderProgram()
	: m_context{ .Program = nullptr }
{
}

template<>
OnyxEngine::RHI::SWShaderProgram::~TShaderProgram()
{
}

template<>
void OnyxEngine::RHI::SWShaderProgram::Attach(const ShaderStageType& p_stage)
{
}

template<>
void OnyxEngine::RHI::SWShaderProgram::Detach(const ShaderStageType& p_stage)
{
}

template<>
void OnyxEngine::RHI::SWShaderProgram::DetachAll()
{
}

template<>
OnyxEngine::Rendering::Settings::ShaderLinkingResult OnyxEngine::RHI::SWShaderProgram::Link()
{
	return Rendering::Settings::ShaderLinkingResult{ .Success = (m_context.Program != nullptr), .Log = {} };
}

template<>
void OnyxEngine::RHI::SWShaderProgram::Bind() const
{
}

template<>
void OnyxEngine::RHI::SWShaderProgram::Unbind() const
{
}

template<>
uint32_t OnyxEngine::RHI::SWShaderProgram::GetID() const
{
	return 0;
}

template<>
bool OnyxEngine::RHI::SWShaderProgram::IsValid() const
{
	return m_context.Program != nullptr;
}

template<>
const OnyxEngine::Rendering::Settings::UniformInfo* OnyxEngine::RHI::SWShaderProgram::GetUniformInfo(std::string_view p_name) const
{
	return nullptr;
}

template<>
const std::unordered_map<std::string, OnyxEngine::Rendering::Settings::UniformInfo>& OnyxEngine::RHI::SWShaderProgram::GetUniforms() const
{
	static const std::unordered_map<std::string, OnyxEngine::Rendering::Settings::UniformInfo> empty;

	return empty;
}

template<>
void OnyxEngine::RHI::SWShaderProgram::QueryUniforms()
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<float>(std::string_view p_name, const float& p_value)
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<int>(std::string_view p_name, const int& p_value)
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<glm::vec2>(std::string_view p_name, const glm::vec2& p_value)
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<glm::vec3>(std::string_view p_name, const glm::vec3& p_value)
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<glm::vec4>(std::string_view p_name, const glm::vec4& p_value)
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<glm::mat3>(std::string_view p_name, const glm::mat3& p_value)
{
}

template<>
template<>
void OnyxEngine::RHI::SWShaderProgram::SetUniform<glm::mat4>(std::string_view p_name, const glm::mat4& p_value)
{
}

template<>
template<>
float OnyxEngine::RHI::SWShaderProgram::GetUniform<float>(std::string_view p_name) const
{
	return 0.0f;
}

template<>
template<>
int OnyxEngine::RHI::SWShaderProgram::GetUniform<int>(std::string_view p_name) const
{
	return 0;
}

template<>
template<>
glm::vec2 OnyxEngine::RHI::SWShaderProgram::GetUniform<glm::vec2>(std::string_view p_name) const
{
	return glm::vec2(0.0f);
}

template<>
template<>
glm::vec3 OnyxEngine::RHI::SWShaderProgram::GetUniform<glm::vec3>(std::string_view p_name) const
{
	return glm::vec3(0.0f);
}

template<>
template<>
glm::vec4 OnyxEngine::RHI::SWShaderProgram::GetUniform<glm::vec4>(std::string_view p_name) const
{
	return glm::vec4(0.0f);
}

template<>
template<>
glm::mat3 OnyxEngine::RHI::SWShaderProgram::GetUniform<glm::mat3>(std::string_view p_name) const
{
	return glm::mat3(1.0f);
}

template<>
template<>
glm::mat4 OnyxEngine::RHI::SWShaderProgram::GetUniform<glm::mat4>(std::string_view p_name) const
{
	return glm::mat4(1.0f);
}
