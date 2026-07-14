#include <glad/glad.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/OpenGL/GLRenderbuffer.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::GLRenderbuffer::TRenderbuffer()
	: m_context{}
{
	glCreateRenderbuffers(1, &m_context.ID);
}

template<>
OnyxRendering::RHI::GLRenderbuffer::~TRenderbuffer()
{
	if (m_context.ID != 0)
	{
		glDeleteRenderbuffers(1, &m_context.ID);
	}
}

template<>
void OnyxRendering::RHI::GLRenderbuffer::Bind() const
{
	glBindRenderbuffer(GL_RENDERBUFFER, m_context.ID);
}

template<>
void OnyxRendering::RHI::GLRenderbuffer::Unbind() const
{
	glBindRenderbuffer(GL_RENDERBUFFER, 0);
}

template<>
uint32_t OnyxRendering::RHI::GLRenderbuffer::GetID() const
{
	return m_context.ID;
}

template<>
void OnyxRendering::RHI::GLRenderbuffer::Allocate(uint16_t p_width, uint16_t p_height, OnyxRendering::Settings::EInternalFormat p_format)
{
	m_context.Width = p_width;
	m_context.Height = p_height;
	m_context.Format = p_format;

	glNamedRenderbufferStorage(m_context.ID, GetEnumValue<GLenum>(p_format), p_width, p_height);

	m_context.IsAllocated = true;
}

template<>
bool OnyxRendering::RHI::GLRenderbuffer::IsValid() const
{
	return m_context.IsAllocated;
}

template<>
void OnyxRendering::RHI::GLRenderbuffer::Resize(uint16_t p_width, uint16_t p_height)
{
	ONYX_ASSERT(IsValid(), "Cannot resize a renderbuffer that has not been allocated");
	m_context.Width = p_width;
	m_context.Height = p_height;

	glNamedRenderbufferStorage(m_context.ID, GetEnumValue<GLenum>(m_context.Format), p_width, p_height);
}

template<>
uint16_t OnyxRendering::RHI::GLRenderbuffer::GetWidth() const
{
	ONYX_ASSERT(IsValid(), "Cannot get width of an invalid renderbuffer");

	return m_context.Width;
}

template<>
uint16_t OnyxRendering::RHI::GLRenderbuffer::GetHeight() const
{
	ONYX_ASSERT(IsValid(), "Cannot get height of an invalid renderbuffer");

	return m_context.Height;
}
