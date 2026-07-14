#include <glad/glad.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/OpenGL/GLShaderStage.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::GLShaderStage::TShaderStage(OnyxRendering::Settings::EShaderType p_type)
	: m_context{ .ID = 0, .Type = p_type }
{
	m_context.ID = glCreateShader(GetEnumValue<GLenum>(p_type));
}

template<>
OnyxRendering::RHI::GLShaderStage::~TShaderStage()
{
	if (m_context.ID != 0)
	{
		glDeleteShader(m_context.ID);
	}
}

template<>
void OnyxRendering::RHI::GLShaderStage::Upload(const std::string& p_source) const
{
	ONYX_ASSERT(m_context.ID != 0, "Cannot upload source to an invalid shader stage");
	const char* sourcePtr = p_source.c_str();
	glShaderSource(m_context.ID, 1, &sourcePtr, nullptr);
}

template<>
OnyxRendering::Settings::ShaderCompilationResult OnyxRendering::RHI::GLShaderStage::Compile() const
{
	ONYX_ASSERT(m_context.ID != 0, "Cannot compile an invalid shader stage");
	glCompileShader(m_context.ID);

	GLint success = 0;
	glGetShaderiv(m_context.ID, GL_COMPILE_STATUS, &success);

	OnyxRendering::Settings::ShaderCompilationResult result;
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
uint32_t OnyxRendering::RHI::GLShaderStage::GetID() const
{
	return m_context.ID;
}
