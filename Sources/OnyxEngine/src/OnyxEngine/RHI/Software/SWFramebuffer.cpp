#include <ObsidianGL/ObsidianGL.h>

#include "OnyxEngine/RHI/Software/SWFramebuffer.h"
#include "OnyxEngine/Rendering/ObsidianGLBindings.h"
#include "OnyxEngine/Tools/Utils/Enum.h"

template<>
OnyxEngine::RHI::SWFramebuffer::TFramebuffer(std::string_view p_debugName)
	: m_context{ .TargetID = 0, .IsValidated = false, .DebugName = std::string(p_debugName) }
{
}

template<>
OnyxEngine::RHI::SWFramebuffer::~TFramebuffer()
{
	if (m_context.TargetID != 0)
	{
		ObsidianGL::DeleteRenderTarget(m_context.TargetID);
	}
}

template<>
void OnyxEngine::RHI::SWFramebuffer::Bind() const
{
}

template<>
void OnyxEngine::RHI::SWFramebuffer::Unbind() const
{
}

template<>
bool OnyxEngine::RHI::SWFramebuffer::Validate()
{
	m_context.IsValidated = (m_context.TargetID != 0);

	return m_context.IsValidated;
}

template<>
bool OnyxEngine::RHI::SWFramebuffer::IsValid() const
{
	return m_context.IsValidated;
}

template<>
void OnyxEngine::RHI::SWFramebuffer::Resize(uint16_t p_width, uint16_t p_height)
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
void OnyxEngine::RHI::SWFramebuffer::Attach<OnyxEngine::RHI::SWTexture>(std::shared_ptr<SWTexture> p_toAttach, Rendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index)
{
	if (m_context.TargetID == 0)
	{
		const auto& desc = p_toAttach->GetDesc();
		m_context.TargetID = ObsidianGL::CreateRenderTarget(desc.Width, desc.Height);
	}

	if (p_attachment == Rendering::Settings::EFramebufferAttachment::COLOR)
	{
		ObsidianGL::SetRenderTargetColorTexture(m_context.TargetID, p_toAttach->GetID());
	}
	else if (p_attachment == Rendering::Settings::EFramebufferAttachment::DEPTH || p_attachment == Rendering::Settings::EFramebufferAttachment::DEPTH_STENCIL)
	{
		ObsidianGL::SetRenderTargetDepthTexture(m_context.TargetID, p_toAttach->GetID());
	}

	const uint32_t key = static_cast<uint32_t>(p_attachment) + p_index;
	m_context.Attachments[key] = p_toAttach;
	m_context.IsValidated = false;
}

template<>
template<>
void OnyxEngine::RHI::SWFramebuffer::AttachLayer<OnyxEngine::RHI::SWTexture>(std::shared_ptr<SWTexture> p_toAttach, Rendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index, uint32_t p_layer)
{
	Attach(p_toAttach, p_attachment, p_index);
}

template<>
template<>
void OnyxEngine::RHI::SWFramebuffer::Attach<OnyxEngine::RHI::SWRenderbuffer>(std::shared_ptr<SWRenderbuffer> p_toAttach, Rendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index)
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
uint32_t OnyxEngine::RHI::SWFramebuffer::GetID() const
{
	return m_context.TargetID;
}

template<>
std::pair<uint16_t, uint16_t> OnyxEngine::RHI::SWFramebuffer::GetSize(Rendering::Settings::EFramebufferAttachment p_attachment) const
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
std::shared_ptr<OnyxEngine::RHI::SWTexture> OnyxEngine::RHI::SWFramebuffer::GetAttachment<OnyxEngine::RHI::SWTexture>(Rendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index) const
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
std::shared_ptr<OnyxEngine::RHI::SWRenderbuffer> OnyxEngine::RHI::SWFramebuffer::GetAttachment<OnyxEngine::RHI::SWRenderbuffer>(Rendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index) const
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
void OnyxEngine::RHI::SWFramebuffer::SetTargetDrawBuffer(uint32_t p_index)
{
}

template<>
void OnyxEngine::RHI::SWFramebuffer::SetTargetDrawBuffer()
{
}

template<>
void OnyxEngine::RHI::SWFramebuffer::SetTargetReadBuffer(uint32_t p_index)
{
}

template<>
void OnyxEngine::RHI::SWFramebuffer::SetTargetReadBuffer()
{
}

template<>
void OnyxEngine::RHI::SWFramebuffer::BlitToBackBuffer(uint16_t p_backBufferWidth, uint16_t p_backBufferHeight) const
{
}

template<>
const std::string& OnyxEngine::RHI::SWFramebuffer::GetDebugName() const
{
	return m_context.DebugName;
}
