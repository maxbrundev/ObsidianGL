#include <ObsidianGL/ObsidianGL.h>
#include <ObsidianGL/Defines/Defines.h>

#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/RHI/Software/SWTexture.h"
#include "OnyxRendering/ObsidianGLBindings.h"
#include "OnyxRendering/Utils/Enum.h"

template<>
OnyxRendering::RHI::SWTexture::TTexture(OnyxRendering::Settings::ETextureType p_type, std::string_view p_debugName) : 
TTextureHandle<EBackendType::ObsidianGL, SWTextureHandleContext>(p_type), 
m_textureContext{ .Descriptor = {}, .IsAllocated = false, .DebugName = std::string(p_debugName) }
{
	m_context.PoolID = ObsidianGL::CreateTexture();
	CreationEvent.Invoke(*this);
}

template<>
OnyxRendering::RHI::SWTexture::~TTexture()
{
	DestructionEvent.Invoke(*this);

	if (m_context.PoolID != 0)
	{
		ObsidianGL::DeleteTexture(m_context.PoolID);
	}
}

template<>
void OnyxRendering::RHI::SWTexture::Allocate(const OnyxRendering::Settings::TextureDescriptor& p_desc)
{
	m_textureContext.Descriptor = p_desc;

	uint32_t id = m_context.PoolID;

	if (GetType() == OnyxRendering::Settings::ETextureType::TEXTURE_2D)
	{
		uint16_t format = GetEnumValue<uint16_t>(p_desc.InternalFormat);
		const void* initialData = p_desc.UseMutableStorage ? p_desc.MutableDescriptor.Data : nullptr;
		ObsidianGL::SetTextureData(id, p_desc.Width, p_desc.Height, format, initialData);
	}

	ObsidianGL::SetTextureParameter(id, OGL_TEXTURE_MIN_FILTER, GetEnumValue<uint16_t>(p_desc.MinFilter));
	ObsidianGL::SetTextureParameter(id, OGL_TEXTURE_MAG_FILTER, GetEnumValue<uint16_t>(p_desc.MagFilter));
	ObsidianGL::SetTextureParameter(id, OGL_TEXTURE_WRAP_S, GetEnumValue<uint16_t>(p_desc.WrapS));
	ObsidianGL::SetTextureParameter(id, OGL_TEXTURE_WRAP_T, GetEnumValue<uint16_t>(p_desc.WrapT));

	m_textureContext.IsAllocated = true;
}

template<>
bool OnyxRendering::RHI::SWTexture::IsValid() const
{
	return m_context.PoolID != 0 && m_textureContext.IsAllocated;
}

template<>
bool OnyxRendering::RHI::SWTexture::IsMutable() const
{
	return m_textureContext.Descriptor.UseMutableStorage;
}

template<>
void OnyxRendering::RHI::SWTexture::Upload(const void* p_data, OnyxRendering::Settings::EPixelFormat p_format, OnyxRendering::Settings::EPixelType p_type)
{
	uint16_t format = GetEnumValue<uint16_t>(p_format);
	ObsidianGL::SetTextureData(m_context.PoolID, m_textureContext.Descriptor.Width, m_textureContext.Descriptor.Height, format, p_data);
}

template<>
void OnyxRendering::RHI::SWTexture::UploadFace(uint32_t p_faceIndex, const void* p_data, OnyxRendering::Settings::EPixelFormat p_format, OnyxRendering::Settings::EPixelType p_type)
{
	uint16_t format = GetEnumValue<uint16_t>(p_format);
	ObsidianGL::SetTextureFaceData(m_context.PoolID, p_faceIndex, m_textureContext.Descriptor.Width, m_textureContext.Descriptor.Height, format, p_data);
}

template<>
void OnyxRendering::RHI::SWTexture::Resize(uint32_t p_width, uint32_t p_height)
{
	ONYX_ASSERT(IsMutable(), "Cannot resize an immutable texture");
	m_textureContext.Descriptor.Width = p_width;
	m_textureContext.Descriptor.Height = p_height;

	uint16_t format = GetEnumValue<uint16_t>(m_textureContext.Descriptor.InternalFormat);
	ObsidianGL::SetTextureData(m_context.PoolID, p_width, p_height, format, nullptr);
}

template<>
const OnyxRendering::Settings::TextureDescriptor& OnyxRendering::RHI::SWTexture::GetDesc() const
{
	return m_textureContext.Descriptor;
}

template<>
void OnyxRendering::RHI::SWTexture::GenerateMipmaps() const
{
}

template<>
void OnyxRendering::RHI::SWTexture::SetBorderColor(const glm::vec4&)
{
}

template<>
const std::string& OnyxRendering::RHI::SWTexture::GetDebugName() const
{
	return m_textureContext.DebugName;
}
