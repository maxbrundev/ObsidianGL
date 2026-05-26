#include <stdexcept>
#include <string>

#include <glad/glad.h>

#include <glm/gtc/type_ptr.hpp>

#include "OnyxEngine/Debug/Logger.h"
#include "OnyxEngine/RHI/OpenGL/GLBackend.h"
#include "OnyxEngine/Rendering/OpenGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

namespace
{
	std::string GetString(uint32_t p_parameter)
	{
		const GLubyte* result = glGetString(p_parameter);

		return result ? reinterpret_cast<const char*>(result) : std::string();
	}

	void GLAPIENTRY GLDebugMessageCallback(GLenum p_source, GLenum p_type, GLuint p_id, GLenum p_severity, GLsizei p_length, const GLchar* p_message, const void* p_userParam)
	{
		if (p_id == 131169 || p_id == 131185 || p_id == 131218 || p_id == 131204) return;

		std::string output;

		output += "OpenGL Debug Message:\n";
		output += "Debug message (" + std::to_string(p_id) + "): " + p_message + "\n";

		switch (p_source)
		{
		case GL_DEBUG_SOURCE_API:             output += "Source: API";             break;
		case GL_DEBUG_SOURCE_WINDOW_SYSTEM:   output += "Source: Window System";   break;
		case GL_DEBUG_SOURCE_SHADER_COMPILER: output += "Source: Shader Compiler"; break;
		case GL_DEBUG_SOURCE_THIRD_PARTY:     output += "Source: Third Party";     break;
		case GL_DEBUG_SOURCE_APPLICATION:     output += "Source: Application";     break;
		case GL_DEBUG_SOURCE_OTHER:           output += "Source: Other";           break;
		}

		output += "\n";

		switch (p_type)
		{
		case GL_DEBUG_TYPE_ERROR:               output += "Type: Error";               break;
		case GL_DEBUG_TYPE_DEPRECATED_BEHAVIOR: output += "Type: Deprecated Behaviour"; break;
		case GL_DEBUG_TYPE_UNDEFINED_BEHAVIOR:  output += "Type: Undefined Behaviour";  break;
		case GL_DEBUG_TYPE_PORTABILITY:         output += "Type: Portability";          break;
		case GL_DEBUG_TYPE_PERFORMANCE:         output += "Type: Performance";          break;
		case GL_DEBUG_TYPE_MARKER:              output += "Type: Marker";               break;
		case GL_DEBUG_TYPE_PUSH_GROUP:          output += "Type: Push Group";           break;
		case GL_DEBUG_TYPE_POP_GROUP:           output += "Type: Pop Group";            break;
		case GL_DEBUG_TYPE_OTHER:               output += "Type: Other";                break;
		}

		output += "\n";

		switch (p_severity)
		{
		case GL_DEBUG_SEVERITY_HIGH:         output += "Severity: High";         break;
		case GL_DEBUG_SEVERITY_MEDIUM:       output += "Severity: Medium";       break;
		case GL_DEBUG_SEVERITY_LOW:          output += "Severity: Low";          break;
		case GL_DEBUG_SEVERITY_NOTIFICATION: output += "Severity: Notification"; break;
		}

		switch (p_severity)
		{
		case GL_DEBUG_SEVERITY_HIGH: ONYX_LOG_ERROR(output); break;
		case GL_DEBUG_SEVERITY_MEDIUM: ONYX_LOG_WARNING(output); break;
		case GL_DEBUG_SEVERITY_LOW: ONYX_LOG_INFO(output); break;
		case GL_DEBUG_SEVERITY_NOTIFICATION: ONYX_LOG_INFO(output); break;
		}
	}
}

template<>
OnyxEngine::RHI::GLBackend::~TBackend()
{
}

template<>
OnyxEngine::Rendering::Data::PipelineState OnyxEngine::RHI::GLBackend::Init(bool p_debug)
{
	if (!gladLoadGL())
	{
		throw std::runtime_error("GLBackend: GLAD failed to initialize");
	}

	if (p_debug)
	{
		glEnable(GL_DEBUG_OUTPUT);
		glEnable(GL_DEBUG_OUTPUT_SYNCHRONOUS);
		glDebugMessageCallback(GLDebugMessageCallback, nullptr);
	}

	glEnable(GL_TEXTURE_CUBE_MAP_SEAMLESS);
	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glCullFace(GL_BACK);

	return Rendering::Data::PipelineState{};
}

template<>
void OnyxEngine::RHI::GLBackend::OnFrameCompleted()
{
}

template<>
void OnyxEngine::RHI::GLBackend::Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer)
{
	GLbitfield clearMask = 0;

	if (p_colorBuffer) clearMask |= GL_COLOR_BUFFER_BIT;

	if (p_depthBuffer) clearMask |= GL_DEPTH_BUFFER_BIT;

	if (p_stencilBuffer) clearMask |= GL_STENCIL_BUFFER_BIT;

	if (clearMask != 0)
	{
		glClear(clearMask);
	}
}

template<>
void OnyxEngine::RHI::GLBackend::ReadPixels(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height, Rendering::Settings::EPixelDataFormat p_format, Rendering::Settings::EPixelDataType p_type, void* p_data)
{
	glReadPixels(static_cast<GLint>(p_x), static_cast<GLint>(p_y), static_cast<GLsizei>(p_width), static_cast<GLsizei>(p_height), GetEnumValue<GLenum>(p_format), GetEnumValue<GLenum>(p_type), p_data);
}

template<>
void OnyxEngine::RHI::GLBackend::SetClearColor(float p_red, float p_green, float p_blue, float p_alpha)
{
	glClearColor(p_red, p_green, p_blue, p_alpha);
}

template<>
void OnyxEngine::RHI::GLBackend::SetViewport(uint32_t p_x, uint32_t p_y, uint32_t p_width, uint32_t p_height)
{
	glViewport(static_cast<GLint>(p_x), static_cast<GLint>(p_y), static_cast<GLsizei>(p_width), static_cast<GLsizei>(p_height));
}

template<>
void OnyxEngine::RHI::GLBackend::DrawElements(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount)
{
	glDrawElements(GetEnumValue<GLenum>(p_mode), static_cast<GLsizei>(p_indexCount), GL_UNSIGNED_INT, nullptr);
}

template<>
void OnyxEngine::RHI::GLBackend::DrawElementsInstanced(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_indexCount, uint32_t p_instances)
{
	glDrawElementsInstanced(GetEnumValue<GLenum>(p_mode), static_cast<GLsizei>(p_indexCount), GL_UNSIGNED_INT, nullptr, static_cast<GLsizei>(p_instances));
}

template<>
void OnyxEngine::RHI::GLBackend::DrawArrays(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount)
{
	glDrawArrays(GetEnumValue<GLenum>(p_mode), 0, static_cast<GLsizei>(p_vertexCount));
}

template<>
void OnyxEngine::RHI::GLBackend::DrawArraysInstanced(Rendering::Settings::EPrimitiveMode p_mode, uint32_t p_vertexCount, uint32_t p_instances)
{
	glDrawArraysInstanced(GetEnumValue<GLenum>(p_mode), 0, static_cast<GLsizei>(p_vertexCount), static_cast<GLsizei>(p_instances));
}

template<>
void OnyxEngine::RHI::GLBackend::SetRasterizationMode(Rendering::Settings::ERasterizationMode p_mode)
{
	glPolygonMode(GL_FRONT_AND_BACK, GetEnumValue<GLenum>(p_mode));
}

template<>
void OnyxEngine::RHI::GLBackend::SetRasterizationLinesWidth(float p_width)
{
	glLineWidth(p_width);
}

template<>
void OnyxEngine::RHI::GLBackend::SetPointSize(float p_size)
{
	glPointSize(p_size);
}

template<>
void OnyxEngine::RHI::GLBackend::SetCapability(Rendering::Settings::ERenderingCapability p_capability, bool p_enable)
{
	if (p_capability == Rendering::Settings::ERenderingCapability::ALPHA_TEST)
	{
		return;
	}
	(p_enable ? glEnable : glDisable)(GetEnumValue<GLenum>(p_capability));
}

template<>
bool OnyxEngine::RHI::GLBackend::GetCapability(Rendering::Settings::ERenderingCapability p_capability) const
{
	if (p_capability == Rendering::Settings::ERenderingCapability::ALPHA_TEST)
	{
		return false;
	}

	return glIsEnabled(GetEnumValue<GLenum>(p_capability)) == GL_TRUE;
}

template<>
void OnyxEngine::RHI::GLBackend::SetDepthAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm)
{
	glDepthFunc(GetEnumValue<GLenum>(p_algorithm));
}

template<>
void OnyxEngine::RHI::GLBackend::SetDepthWriting(bool p_enable)
{
	glDepthMask(p_enable);
}

template<>
void OnyxEngine::RHI::GLBackend::SetAlphaAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm, float p_reference)
{
}

template<>
void OnyxEngine::RHI::GLBackend::SetStencilAlgorithm(Rendering::Settings::EComparaisonAlgorithm p_algorithm, int32_t p_reference, uint32_t p_mask)
{
	glStencilFunc(GetEnumValue<GLenum>(p_algorithm), static_cast<GLint>(p_reference), static_cast<GLuint>(p_mask));
}

template<>
void OnyxEngine::RHI::GLBackend::SetStencilMask(uint32_t p_mask)
{
	glStencilMask(static_cast<GLuint>(p_mask));
}

template<>
void OnyxEngine::RHI::GLBackend::SetStencilOperations(Rendering::Settings::EOperation p_stencilFail, Rendering::Settings::EOperation p_depthFail, Rendering::Settings::EOperation p_bothPass)
{
	glStencilOp(GetEnumValue<GLenum>(p_stencilFail), GetEnumValue<GLenum>(p_depthFail), GetEnumValue<GLenum>(p_bothPass));
}

template<>
void OnyxEngine::RHI::GLBackend::SetColorWriting(bool p_enableRed, bool p_enableGreen, bool p_enableBlue, bool p_enableAlpha)
{
	glColorMask(p_enableRed, p_enableGreen, p_enableBlue, p_enableAlpha);
}

template<>
void OnyxEngine::RHI::GLBackend::SetBlendingFunction(Rendering::Settings::EBlendingFactor p_sourceFactor, Rendering::Settings::EBlendingFactor p_destinationFactor)
{
	glBlendFunc(GetEnumValue<GLenum>(p_sourceFactor), GetEnumValue<GLenum>(p_destinationFactor));
}

template<>
void OnyxEngine::RHI::GLBackend::SetBlendingEquation(Rendering::Settings::EBlendingEquation p_equation)
{
	glBlendEquation(GetEnumValue<GLenum>(p_equation));
}

template<>
void OnyxEngine::RHI::GLBackend::SetCullFace(Rendering::Settings::ECullFace p_cullFace)
{
	glCullFace(GetEnumValue<GLenum>(p_cullFace));
}

template<>
void OnyxEngine::RHI::GLBackend::SetFrontFace(Rendering::Settings::EFrontFace p_frontFace)
{
	glFrontFace(GetEnumValue<GLenum>(p_frontFace));
}

template<>
void OnyxEngine::RHI::GLBackend::SetShader(uint32_t p_programId)
{
	glUseProgram(p_programId);
}

template<>
void OnyxEngine::RHI::GLBackend::SetVertexBuffer(uint32_t p_buffer)
{
}

template<>
void OnyxEngine::RHI::GLBackend::SetIndexBuffer(uint32_t p_buffer)
{
}

template<>
void OnyxEngine::RHI::GLBackend::SetUniform(uint8_t p_slot, int p_value) {}

template<>
void OnyxEngine::RHI::GLBackend::SetUniform(uint8_t p_slot, float p_value) {}

template<>
void OnyxEngine::RHI::GLBackend::SetUniform(uint8_t p_slot, const glm::vec2& p_value) {}

template<>
void OnyxEngine::RHI::GLBackend::SetUniform(uint8_t p_slot, const glm::vec3& p_value) {}

template<>
void OnyxEngine::RHI::GLBackend::SetUniform(uint8_t p_slot, const glm::vec4& p_value) {}

template<>
void OnyxEngine::RHI::GLBackend::SetUniform(uint8_t p_slot, const glm::mat4& p_value) {}

template<>
std::string OnyxEngine::RHI::GLBackend::GetVendor()
{
	return GetString(GL_VENDOR);
}

template<>
std::string OnyxEngine::RHI::GLBackend::GetHardware()
{
	return GetString(GL_RENDERER);
}

template<>
std::string OnyxEngine::RHI::GLBackend::GetVersion()
{
	return GetString(GL_VERSION);
}

template<>
std::string OnyxEngine::RHI::GLBackend::GetShadingLanguageVersion()
{
	return GetString(GL_SHADING_LANGUAGE_VERSION);
}
