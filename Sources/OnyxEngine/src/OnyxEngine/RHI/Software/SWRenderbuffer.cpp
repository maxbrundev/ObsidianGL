#include <ObsidianGL/ObsidianGL.h>

#include "OnyxEngine/RHI/Software/SWRenderbuffer.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::SWRenderbuffer::TRenderbuffer()
	: m_context{}
{
}

template<>
OnyxEngine::RHI::SWRenderbuffer::~TRenderbuffer()
{
}

template<>
void OnyxEngine::RHI::SWRenderbuffer::Bind() const
{
}

template<>
void OnyxEngine::RHI::SWRenderbuffer::Unbind() const
{
}

template<>
uint32_t OnyxEngine::RHI::SWRenderbuffer::GetID() const
{
	return m_context.TargetId;
}

template<>
void OnyxEngine::RHI::SWRenderbuffer::Allocate(uint16_t p_width, uint16_t p_height, Rendering::Settings::EInternalFormat p_format)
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
bool OnyxEngine::RHI::SWRenderbuffer::IsValid() const
{
	return m_context.Width > 0 && m_context.Height > 0;
}

template<>
void OnyxEngine::RHI::SWRenderbuffer::Resize(uint16_t p_width, uint16_t p_height)
{
	m_context.Width = p_width;
	m_context.Height = p_height;

	if (m_context.TargetId != 0)
	{
		ObsidianGL::ResizeRenderTarget(m_context.TargetId, p_width, p_height);
	}
}

template<>
uint16_t OnyxEngine::RHI::SWRenderbuffer::GetWidth() const
{
	return m_context.Width;
}

template<>
uint16_t OnyxEngine::RHI::SWRenderbuffer::GetHeight() const
{
	return m_context.Height;
}
