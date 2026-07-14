#include <ObsidianGL/ObsidianGL.h>

#include "OnyxRendering/RHI/Software/SWRenderbuffer.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWRenderbuffer::TRenderbuffer()
	: m_context{}
{
}

template<>
OnyxRendering::RHI::SWRenderbuffer::~TRenderbuffer()
{
}

template<>
void OnyxRendering::RHI::SWRenderbuffer::Bind() const
{
}

template<>
void OnyxRendering::RHI::SWRenderbuffer::Unbind() const
{
}

template<>
uint32_t OnyxRendering::RHI::SWRenderbuffer::GetID() const
{
	return m_context.TargetId;
}

template<>
void OnyxRendering::RHI::SWRenderbuffer::Allocate(uint16_t p_width, uint16_t p_height, OnyxRendering::Settings::EInternalFormat p_format)
{
	m_context.Width = p_width;
	m_context.Height = p_height;
	m_context.Format = p_format;

	if (m_context.TargetId == 0)
	{
		m_context.TargetId = ObsidianGL::CreateRenderTarget(p_width, p_height);
	}
	else
	{
		ObsidianGL::ResizeRenderTarget(m_context.TargetId, p_width, p_height);
	}
}

template<>
bool OnyxRendering::RHI::SWRenderbuffer::IsValid() const
{
	return m_context.Width > 0 && m_context.Height > 0;
}

template<>
void OnyxRendering::RHI::SWRenderbuffer::Resize(uint16_t p_width, uint16_t p_height)
{
	m_context.Width = p_width;
	m_context.Height = p_height;

	if (m_context.TargetId != 0)
	{
		ObsidianGL::ResizeRenderTarget(m_context.TargetId, p_width, p_height);
	}
}

template<>
uint16_t OnyxRendering::RHI::SWRenderbuffer::GetWidth() const
{
	return m_context.Width;
}

template<>
uint16_t OnyxRendering::RHI::SWRenderbuffer::GetHeight() const
{
	return m_context.Height;
}
