#include <glad/glad.h>

#include "OnyxEngine/Debug/Assertion.h"
#include "OnyxEngine/RHI/OpenGL/GLShaderStage.h"
#include "OnyxEngine/Rendering/OpenGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::GLShaderStage::TShaderStage(Rendering::Settings::EShaderType p_type)
	: m_context{ .ID = 0, .Type = p_type }
{
	m_context.ID = glCreateShader(GetEnumValue<GLenum>(p_type));
}

template<>
OnyxEngine::RHI::GLShaderStage::~TShaderStage()
{
	if (m_context.ID != 0)
	{
		glDeleteShader(m_context.ID);
	}
}

template<>
void OnyxEngine::RHI::GLShaderStage::Upload(const std::string& p_source) const
{
	ONYX_ASSERT(m_context.ID != 0, "Cannot upload source to an invalid shader stage");
	const char* sourcePtr = p_source.c_str();
	glShaderSource(m_context.ID, 1, &sourcePtr, nullptr);
}

template<>
OnyxEngine::Rendering::Settings::ShaderCompilationResult OnyxEngine::RHI::GLShaderStage::Compile() const
{
	ONYX_ASSERT(m_context.ID != 0, "Cannot compile an invalid shader stage");
	glCompileShader(m_context.ID);

	GLint success = 0;
	glGetShaderiv(m_context.ID, GL_COMPILE_STATUS, &success);

	Rendering::Settings::ShaderCompilationResult result;
	result.Success = (success == GL_TRUE);

	if (!result.Success)
	{
		GLint logLength = 0;
		glGetShaderiv(m_context.ID, GL_INFO_LOG_LENGTH, &logLength);

		if (logLength > 0)
		{
			result.Log.resize(static_cast<size_t>(logLength));
			glGetShaderInfoLog(m_context.ID, logLength, nullptr, result.Log.data());
		}
	}

	return result;
}

template<>
uint32_t OnyxEngine::RHI::GLShaderStage::GetID() const
{
	return m_context.ID;
}
