#include <array>

#include <glad/glad.h>

#include <glm/gtc/type_ptr.hpp>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/OpenGL/GLShaderProgram.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

namespace
{
	constexpr bool IsReservedUniform(std::string_view p_name)
	{
		return p_name.starts_with("ubo_") || p_name.starts_with("ReflectionUBO");
	}
}

int32_t OnyxRendering::RHI::GLShaderProgramContext::GetUniformLocation(std::string_view p_name)
{
	const std::string name(p_name);

	const auto it = UniformsLocationCache.find(name);

	if (it != UniformsLocationCache.end())
	{
		return static_cast<int32_t>(it->second);
	}

	const int32_t location = glGetUniformLocation(ID, name.c_str());

	if (location >= 0)
	{
		UniformsLocationCache.emplace(name, static_cast<uint32_t>(location));
	}

	return location;
}

template<>
OnyxRendering::RHI::GLShaderProgram::TShaderProgram()
	: m_context{ .ID = glCreateProgram() }
{
}

template<>
OnyxRendering::RHI::GLShaderProgram::~TShaderProgram()
{
	if (m_context.ID != 0)
	{
		glDeleteProgram(m_context.ID);
	}
}

template<>
void OnyxRendering::RHI::GLShaderProgram::Attach(const ShaderStageType& p_stage)
{
	ONYX_ASSERT(IsValid(), "Cannot attach a stage to an invalid shader program");
	glAttachShader(m_context.ID, p_stage.GetID());
	m_context.AttachedStages.emplace_back(p_stage);
}

template<>
void OnyxRendering::RHI::GLShaderProgram::Detach(const ShaderStageType& p_stage)
{
	ONYX_ASSERT(IsValid(), "Cannot detach a stage from an invalid shader program");
	glDetachShader(m_context.ID, p_stage.GetID());

	auto& stages = m_context.AttachedStages;
	stages.erase(
		std::remove_if(stages.begin(), stages.end(),
			[&p_stage](const auto& p_ref)
			{
				return p_ref.get().GetID() == p_stage.GetID();
			}),
		stages.end()
	);
}

template<>
void OnyxRendering::RHI::GLShaderProgram::DetachAll()
{
	for (auto& stage : m_context.AttachedStages)
	{
		glDetachShader(m_context.ID, stage.get().GetID());
	}

	m_context.AttachedStages.clear();
}

template<>
OnyxRendering::Settings::ShaderLinkingResult OnyxRendering::RHI::GLShaderProgram::Link()
{
	ONYX_ASSERT(IsValid(), "Cannot link an invalid shader program");
	glLinkProgram(m_context.ID);

	GLint linkStatus = 0;
	glGetProgramiv(m_context.ID, GL_LINK_STATUS, &linkStatus);
	const bool success = (linkStatus == GL_TRUE);

	std::string message;

	if (!success)
	{
		GLint logLength = 0;
		glGetProgramiv(m_context.ID, GL_INFO_LOG_LENGTH, &logLength);

		if (logLength > 0)
		{
			message.resize(static_cast<size_t>(logLength));
			glGetProgramInfoLog(m_context.ID, logLength, nullptr, message.data());
		}
	}

	return { .Success = success, .Log = std::move(message) };
}

template<>
void OnyxRendering::RHI::GLShaderProgram::Bind() const
{
	glUseProgram(m_context.ID);
}

template<>
void OnyxRendering::RHI::GLShaderProgram::Unbind() const
{
	glUseProgram(0);
}

template<>
uint32_t OnyxRendering::RHI::GLShaderProgram::GetID() const
{
	return m_context.ID;
}

template<>
bool OnyxRendering::RHI::GLShaderProgram::IsValid() const
{
	return m_context.ID != 0;
}

template<>
const OnyxRendering::Settings::UniformInfo* OnyxRendering::RHI::GLShaderProgram::GetUniformInfo(std::string_view p_name) const
{
	const auto it = m_context.Uniforms.find(std::string(p_name));

	if (it == m_context.Uniforms.end())
	{
		return nullptr;
	}

	return &it->second;
}

template<>
const std::unordered_map<std::string, OnyxRendering::Settings::UniformInfo>& OnyxRendering::RHI::GLShaderProgram::GetUniforms() const
{
	return m_context.Uniforms;
}

#define DECLARE_SET_UNIFORM_FUNCTION(type, func, ...) \
template<> \
template<> \
void OnyxRendering::RHI::GLShaderProgram::SetUniform<type>(std::string_view p_name, const type& p_value) \
{ \
	if (const int32_t location = m_context.GetUniformLocation(p_name); location >= 0) \
	{ \
		func(m_context.ID, location, __VA_ARGS__); \
	} \
}

#define DECLARE_GET_UNIFORM_FUNCTION(type, gl_type, func) \
template<> \
template<> \
type OnyxRendering::RHI::GLShaderProgram::GetUniform<type>(std::string_view p_name) const \
{ \
	type result{}; \
	if (const int32_t location = const_cast<GLShaderProgramContext&>(m_context).GetUniformLocation(p_name); location >= 0) \
	{ \
		func(m_context.ID, location, reinterpret_cast<gl_type*>(&result)); \
	} \
	return result; \
}

DECLARE_SET_UNIFORM_FUNCTION(int, glProgramUniform1i, p_value)
DECLARE_SET_UNIFORM_FUNCTION(float, glProgramUniform1f, p_value)
DECLARE_SET_UNIFORM_FUNCTION(glm::vec2, glProgramUniform2fv, 1, glm::value_ptr(p_value))
DECLARE_SET_UNIFORM_FUNCTION(glm::vec3, glProgramUniform3fv, 1, glm::value_ptr(p_value))
DECLARE_SET_UNIFORM_FUNCTION(glm::vec4, glProgramUniform4fv, 1, glm::value_ptr(p_value))
DECLARE_SET_UNIFORM_FUNCTION(glm::mat3, glProgramUniformMatrix3fv, 1, GL_FALSE, glm::value_ptr(p_value))
DECLARE_SET_UNIFORM_FUNCTION(glm::mat4, glProgramUniformMatrix4fv, 1, GL_FALSE, glm::value_ptr(p_value))

DECLARE_GET_UNIFORM_FUNCTION(int, GLint, glGetUniformiv)
DECLARE_GET_UNIFORM_FUNCTION(float, GLfloat, glGetUniformfv)
DECLARE_GET_UNIFORM_FUNCTION(glm::vec2, GLfloat, glGetUniformfv)
DECLARE_GET_UNIFORM_FUNCTION(glm::vec3, GLfloat, glGetUniformfv)
DECLARE_GET_UNIFORM_FUNCTION(glm::vec4, GLfloat, glGetUniformfv)
DECLARE_GET_UNIFORM_FUNCTION(glm::mat3, GLfloat, glGetUniformfv)
DECLARE_GET_UNIFORM_FUNCTION(glm::mat4, GLfloat, glGetUniformfv)

template<>
void OnyxRendering::RHI::GLShaderProgram::QueryUniforms()
{
	ONYX_ASSERT(IsValid(), "Cannot query uniforms on an invalid shader program");

	m_context.UniformsLocationCache.clear();
	m_context.Uniforms.clear();

	GLint activeUniformCount = 0;
	glGetProgramiv(m_context.ID, GL_ACTIVE_UNIFORMS, &activeUniformCount);

	std::array<GLchar, 256> nameBuffer;

	for (GLint i = 0; i < activeUniformCount; ++i)
	{
		GLint arraySize = 0;
		GLenum type = 0;
		GLsizei actualLength = 0;

		glGetActiveUniform(m_context.ID, i, static_cast<GLsizei>(nameBuffer.size()), &actualLength, &arraySize, &type, nameBuffer.data());

		const std::string name(nameBuffer.data(), static_cast<size_t>(actualLength));

		if (IsReservedUniform(name))
		{
			continue;
		}

		const int32_t location = glGetUniformLocation(m_context.ID, name.c_str());

		if (location < 0)
		{
			continue;
		}

		m_context.UniformsLocationCache.emplace(name, static_cast<uint32_t>(location));

		const OnyxRendering::Settings::EUniformType uniformType = GetValueEnum<OnyxRendering::Settings::EUniformType, GLenum>(type);

		std::any defaultValue;
		switch (type)
		{
		case GL_BOOL:
		case GL_INT: defaultValue = GetUniform<int>(name); break;
		case GL_FLOAT: defaultValue = GetUniform<float>(name); break;
		case GL_FLOAT_VEC2: defaultValue = GetUniform<glm::vec2>(name); break;
		case GL_FLOAT_VEC3: defaultValue = GetUniform<glm::vec3>(name); break;
		case GL_FLOAT_VEC4: defaultValue = GetUniform<glm::vec4>(name); break;
		case GL_FLOAT_MAT3: defaultValue = GetUniform<glm::mat3>(name); break;
		case GL_FLOAT_MAT4: defaultValue = GetUniform<glm::mat4>(name); break;
		case GL_SAMPLER_2D: defaultValue = std::make_any<void*>(nullptr); break;
		case GL_SAMPLER_CUBE: defaultValue = std::make_any<void*>(nullptr); break;
		default: continue;
		}

		m_context.Uniforms.emplace(name, OnyxRendering::Settings::UniformInfo {
			.Type = uniformType,
			.Name = name,
			.DefaultValue = defaultValue
		});
	}
}
