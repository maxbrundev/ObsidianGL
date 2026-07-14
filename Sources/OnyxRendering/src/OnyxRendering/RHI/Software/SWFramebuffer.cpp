#include <ObsidianGL/ObsidianGL.h>

#include "OnyxRendering/RHI/Software/SWFramebuffer.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWFramebuffer::TFramebuffer(std::string_view p_debugName)
	: m_context{ .TargetID = 0, .IsValidated = false, .DebugName = std::string(p_debugName) }
{
}

template<>
OnyxRendering::RHI::SWFramebuffer::~TFramebuffer()
{
	if (m_context.TargetID != 0)
	{
		ObsidianGL::DeleteRenderTarget(m_context.TargetID);
	}
}

template<>
void OnyxRendering::RHI::SWFramebuffer::Bind() const
{
}

template<>
void OnyxRendering::RHI::SWFramebuffer::Unbind() const
{
}

template<>
bool OnyxRendering::RHI::SWFramebuffer::Validate()
{
	m_context.IsValidated = (m_context.TargetID != 0);

	return m_context.IsValidated;
}

template<>
bool OnyxRendering::RHI::SWFramebuffer::IsValid() const
{
	return m_context.IsValidated;
}

template<>
void OnyxRendering::RHI::SWFramebuffer::Resize(uint16_t p_width, uint16_t p_height)
{
	if (m_context.TargetID != 0)
	{
		ObsidianGL::ResizeRenderTarget(m_context.TargetID, p_width, p_height);
	}

	for (auto& [key, attachment] : m_context.Attachments)
	{
		if (const auto pval = std::get_if<std::shared_ptr<SWTexture>>(&attachment); pval && *pval)
		{
			(*pval)->Resize(p_width, p_height);
		}
		else if (const auto pval = std::get_if<std::shared_ptr<SWRenderbuffer>>(&attachment); pval && *pval)
		{
			(*pval)->Resize(p_width, p_height);
		}
	}
}

template<>
template<>
void OnyxRendering::RHI::SWFramebuffer::Attach<OnyxRendering::RHI::SWTexture>(std::shared_ptr<SWTexture> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index)
{
	if (m_context.TargetID == 0)
	{
		const auto& desc = p_toAttach->GetDesc();
		m_context.TargetID = ObsidianGL::CreateRenderTarget(desc.Width, desc.Height);
	}

	if (p_attachment == OnyxRendering::Settings::EFramebufferAttachment::COLOR)
	{
		ObsidianGL::SetRenderTargetColorTexture(m_context.TargetID, p_toAttach->GetID());
	}
	else if (p_attachment == OnyxRendering::Settings::EFramebufferAttachment::DEPTH || p_attachment == OnyxRendering::Settings::EFramebufferAttachment::DEPTH_STENCIL)
	{
		ObsidianGL::SetRenderTargetDepthTexture(m_context.TargetID, p_toAttach->GetID());
	}

	const uint32_t key = static_cast<uint32_t>(p_attachment) + p_index;
	m_context.Attachments[key] = p_toAttach;
	m_context.IsValidated = false;
}

template<>
template<>
void OnyxRendering::RHI::SWFramebuffer::AttachLayer<OnyxRendering::RHI::SWTexture>(std::shared_ptr<SWTexture> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index, uint32_t p_layer)
{
	Attach(p_toAttach, p_attachment, p_index);
}

template<>
template<>
void OnyxRendering::RHI::SWFramebuffer::Attach<OnyxRendering::RHI::SWRenderbuffer>(std::shared_ptr<SWRenderbuffer> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index)
{
	if (m_context.TargetID == 0)
	{
		m_context.TargetID = ObsidianGL::CreateRenderTarget(p_toAttach->GetWidth(), p_toAttach->GetHeight());
	}

	const uint32_t key = static_cast<uint32_t>(p_attachment) + p_index;
	m_context.Attachments[key] = p_toAttach;
	m_context.IsValidated = false;
}

template<>
uint32_t OnyxRendering::RHI::SWFramebuffer::GetID() const
{
	return m_context.TargetID;
}

template<>
std::pair<uint16_t, uint16_t> OnyxRendering::RHI::SWFramebuffer::GetSize(OnyxRendering::Settings::EFramebufferAttachment p_attachment) const
{
	const uint32_t key = static_cast<uint32_t>(p_attachment);
	auto it = m_context.Attachments.find(key);

	if (it != m_context.Attachments.end())
	{
		if (const auto pval = std::get_if<std::shared_ptr<SWTexture>>(&it->second); pval && *pval)
		{
			const auto& desc = (*pval)->GetDesc();

			return { static_cast<uint16_t>(desc.Width), static_cast<uint16_t>(desc.Height) };
		}
		else if (const auto pval = std::get_if<std::shared_ptr<SWRenderbuffer>>(&it->second); pval && *pval)
		{
			return { (*pval)->GetWidth(), (*pval)->GetHeight() };
		}
	}

	return { 0, 0 };
}

template<>
template<>
std::shared_ptr<OnyxRendering::RHI::SWTexture> OnyxRendering::RHI::SWFramebuffer::GetAttachment<OnyxRendering::RHI::SWTexture>(OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index) const
{
	const uint32_t attachmentIndex = static_cast<uint32_t>(p_attachment) + p_index;

	const auto it = m_context.Attachments.find(attachmentIndex);

	if (it != m_context.Attachments.end())
	{
		if (const auto pval = std::get_if<std::shared_ptr<SWTexture>>(&it->second); pval && *pval)
		{
			return *pval;
		}
	}

	return nullptr;
}

template<>
template<>
std::shared_ptr<OnyxRendering::RHI::SWRenderbuffer> OnyxRendering::RHI::SWFramebuffer::GetAttachment<OnyxRendering::RHI::SWRenderbuffer>(OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index) const
{
	const uint32_t attachmentIndex = static_cast<uint32_t>(p_attachment) + p_index;

	const auto it = m_context.Attachments.find(attachmentIndex);

	if (it != m_context.Attachments.end())
	{
		if (const auto pval = std::get_if<std::shared_ptr<SWRenderbuffer>>(&it->second); pval && *pval)
		{
			return *pval;
		}
	}

	return nullptr;
}

template<>
void OnyxRendering::RHI::SWFramebuffer::SetTargetDrawBuffer(uint32_t p_index)
{
}

template<>
void OnyxRendering::RHI::SWFramebuffer::SetTargetDrawBuffer()
{
}

template<>
void OnyxRendering::RHI::SWFramebuffer::SetTargetReadBuffer(uint32_t p_index)
{
}

template<>
void OnyxRendering::RHI::SWFramebuffer::SetTargetReadBuffer()
{
}

template<>
void OnyxRendering::RHI::SWFramebuffer::BlitToBackBuffer(uint16_t p_backBufferWidth, uint16_t p_backBufferHeight) const
{
}

template<>
const std::string& OnyxRendering::RHI::SWFramebuffer::GetDebugName() const
{
	return m_context.DebugName;
}
