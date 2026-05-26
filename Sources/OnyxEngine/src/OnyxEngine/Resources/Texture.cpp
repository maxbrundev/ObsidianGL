#include "OnyxEngine/Debug/Assertion.h"
#include "OnyxEngine/Resources/Texture.h"

OnyxEngine::RHI::Texture& OnyxEngine::Resources::Texture::GetTexture()
{
	ONYX_ASSERT(m_texture != nullptr, "Trying to access a null Texture");

	return *m_texture;
}

OnyxEngine::Resources::Texture::Texture(const std::string p_path, std::unique_ptr<RHI::Texture>&& p_texture) : path(p_path)
{
	SetTexture(std::move(p_texture));
}

void OnyxEngine::Resources::Texture::SetTexture(std::unique_ptr<RHI::Texture>&& p_texture)
{
	ONYX_ASSERT(p_texture != nullptr, "Cannot assign an invalid texture!");
	m_texture = std::move(p_texture);
}
