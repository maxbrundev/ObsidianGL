#include "OnyxDebug/Assertion.h"
#include "OnyxRendering/Resources/Texture.h"

OnyxRendering::RHI::Texture& OnyxRendering::Resources::Texture::GetTexture()
{
	ONYX_ASSERT(m_texture != nullptr, "Trying to access a null Texture");

	return *m_texture;
}

OnyxRendering::Resources::Texture::Texture(const std::string p_path, std::unique_ptr<RHI::Texture>&& p_texture) : path(p_path)
{
	SetTexture(std::move(p_texture));
}

void OnyxRendering::Resources::Texture::SetTexture(std::unique_ptr<RHI::Texture>&& p_texture)
{
	ONYX_ASSERT(p_texture != nullptr, "Cannot assign an invalid texture!");
	m_texture = std::move(p_texture);
}
