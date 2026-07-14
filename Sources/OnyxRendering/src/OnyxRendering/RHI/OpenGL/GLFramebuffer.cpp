#include <glad/glad.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/OpenGL/GLFramebuffer.h"
#include "OnyxRendering/OpenGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::GLFramebuffer::TFramebuffer(std::string_view p_debugName)
	: m_context{ .ID = 0, .IsValidated = false, .DebugName = std::string(p_debugName) }
{
	glCreateFramebuffers(1, &m_context.ID);
}

template<>
OnyxRendering::RHI::GLFramebuffer::~TFramebuffer()
{
	if (m_context.ID != 0)
	{
		glDeleteFramebuffers(1, &m_context.ID);
	}
}

template<>
void OnyxRendering::RHI::GLFramebuffer::Bind() const
{
	glBindFramebuffer(GL_FRAMEBUFFER, m_context.ID);
}

template<>
void OnyxRendering::RHI::GLFramebuffer::Unbind() const
{
	glBindFramebuffer(GL_FRAMEBUFFER, 0);
}

template<>
bool OnyxRendering::RHI::GLFramebuffer::Validate()
{
	m_context.IsValidated = (glCheckNamedFramebufferStatus(m_context.ID, GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE);

	return m_context.IsValidated;
}

template<>
bool OnyxRendering::RHI::GLFramebuffer::IsValid() const
{
	return m_context.IsValidated;
}

template<>
void OnyxRendering::RHI::GLFramebuffer::Resize(uint16_t p_width, uint16_t p_height)
{
	ONYX_ASSERT(IsValid(), "Cannot resize an invalid framebuffer");

	for (auto& [key, attachment] : m_context.Attachments)
	{
		if (const auto pval = std::get_if<std::shared_ptr<GLTexture>>(&attachment); pval && *pval)
		{
			(*pval)->Resize(p_width, p_height);
		}
		else if (const auto pval = std::get_if<std::shared_ptr<GLRenderbuffer>>(&attachment); pval && *pval)
		{
			(*pval)->Resize(p_width, p_height);
		}
	}
}

template<>
template<>
void OnyxRendering::RHI::GLFramebuffer::Attach<OnyxRendering::RHI::GLTexture>(std::shared_ptr<GLTexture> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index)
{
	ONYX_ASSERT(p_toAttach != nullptr, "Cannot attach a null texture");

	const GLenum glAttachment = GetEnumValue<GLenum>(p_attachment) + p_index;
	glNamedFramebufferTexture(m_context.ID, glAttachment, p_toAttach->GetID(), 0);

	m_context.Attachments[glAttachment] = p_toAttach;
	m_context.IsValidated = false;
}

template<>
template<>
void OnyxRendering::RHI::GLFramebuffer::AttachLayer<OnyxRendering::RHI::GLTexture>(std::shared_ptr<GLTexture> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index, uint32_t p_layer)
{
	ONYX_ASSERT(p_toAttach != nullptr, "Cannot attach a null texture");

	const GLenum glAttachment = GetEnumValue<GLenum>(p_attachment) + p_index;
	glNamedFramebufferTextureLayer(m_context.ID, glAttachment, p_toAttach->GetID(), 0, static_cast<GLint>(p_layer));

	m_context.Attachments[glAttachment] = p_toAttach;
	m_context.IsValidated = false;
}

template<>
template<>
void OnyxRendering::RHI::GLFramebuffer::Attach<OnyxRendering::RHI::GLRenderbuffer>(std::shared_ptr<GLRenderbuffer> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index)
{
	ONYX_ASSERT(p_toAttach != nullptr, "Cannot attach a null renderbuffer");

	const GLenum glAttachment = GetEnumValue<GLenum>(p_attachment) + p_index;
	glNamedFramebufferRenderbuffer(m_context.ID, glAttachment, GL_RENDERBUFFER, p_toAttach->GetID());

	m_context.Attachments[glAttachment] = p_toAttach;
	m_context.IsValidated = false;
}

template<>
uint32_t OnyxRendering::RHI::GLFramebuffer::GetID() const
{
	return m_context.ID;
}

template<>
std::pair<uint16_t, uint16_t> OnyxRendering::RHI::GLFramebuffer::GetSize(OnyxRendering::Settings::EFramebufferAttachment p_attachment) const
{
	const GLenum glAttachment = GetEnumValue<GLenum>(p_attachment);
	const auto it = m_context.Attachments.find(glAttachment);

	if (it != m_context.Attachments.end())
	{
		if (const auto pval = std::get_if<std::shared_ptr<GLTexture>>(&it->second); pval && *pval)
		{
			const auto& desc = (*pval)->GetDesc();

			return { static_cast<uint16_t>(desc.Width), static_cast<uint16_t>(desc.Height) };
		}
		else if (const auto pval = std::get_if<std::shared_ptr<GLRenderbuffer>>(&it->second); pval && *pval)
		{
			return { (*pval)->GetWidth(), (*pval)->GetHeight() };
		}
	}

	return { 0, 0 };
}

template<>
template<>
std::shared_ptr<OnyxRendering::RHI::GLTexture> OnyxRendering::RHI::GLFramebuffer::GetAttachment<OnyxRendering::RHI::GLTexture>(OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index) const
{
	const GLenum attachmentIndex = GetEnumValue<GLenum>(p_attachment) + static_cast<GLenum>(p_index);

	const auto it = m_context.Attachments.find(attachmentIndex);

	if (it != m_context.Attachments.end())
	{
		if (const auto pval = std::get_if<std::shared_ptr<GLTexture>>(&it->second); pval && *pval)
		{
			return *pval;
		}
	}

	return nullptr;
}

template<>
template<>
std::shared_ptr<OnyxRendering::RHI::GLRenderbuffer> OnyxRendering::RHI::GLFramebuffer::GetAttachment<OnyxRendering::RHI::GLRenderbuffer>(OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index) const
{
	const GLenum attachmentIndex = GetEnumValue<GLenum>(p_attachment) + static_cast<GLenum>(p_index);

	const auto it = m_context.Attachments.find(attachmentIndex);

	if (it != m_context.Attachments.end())
	{
		if (const auto pval = std::get_if<std::shared_ptr<GLRenderbuffer>>(&it->second); pval && *pval)
		{
			return *pval;
		}
	}

	return nullptr;
}

template<>
void OnyxRendering::RHI::GLFramebuffer::SetTargetDrawBuffer(uint32_t p_index)
{
	ONYX_ASSERT(IsValid(), "Invalid framebuffer");
	glNamedFramebufferDrawBuffer(m_context.ID, GL_COLOR_ATTACHMENT0 + p_index);
}

template<>
void OnyxRendering::RHI::GLFramebuffer::SetTargetDrawBuffer()
{
	ONYX_ASSERT(IsValid(), "Invalid framebuffer");
	glNamedFramebufferDrawBuffer(m_context.ID, GL_NONE);
}

template<>
void OnyxRendering::RHI::GLFramebuffer::SetTargetReadBuffer(uint32_t p_index)
{
	ONYX_ASSERT(IsValid(), "Invalid framebuffer");
	glNamedFramebufferReadBuffer(m_context.ID, GL_COLOR_ATTACHMENT0 + p_index);
}

template<>
void OnyxRendering::RHI::GLFramebuffer::SetTargetReadBuffer()
{
	ONYX_ASSERT(IsValid(), "Invalid framebuffer");
	glNamedFramebufferReadBuffer(m_context.ID, GL_NONE);
}

template<>
void OnyxRendering::RHI::GLFramebuffer::BlitToBackBuffer(uint16_t p_backBufferWidth, uint16_t p_backBufferHeight) const
{
	ONYX_ASSERT(IsValid(), "Cannot blit an invalid framebuffer");

	const auto [width, height] = GetSize(OnyxRendering::Settings::EFramebufferAttachment::COLOR);

	glBlitNamedFramebuffer(
		m_context.ID, 0,
		0, 0, width, height,
		0, 0, p_backBufferWidth, p_backBufferHeight,
		GL_COLOR_BUFFER_BIT, GL_LINEAR
	);
}

template<>
const std::string& OnyxRendering::RHI::GLFramebuffer::GetDebugName() const
{
	return m_context.DebugName;
}
