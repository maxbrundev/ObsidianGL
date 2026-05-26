#include "OnyxEngine/Resources/Loaders/TextureLoader.h"

#include <array>
#include <memory>

#define STB_IMAGE_IMPLEMENTATION
#include <stb_image/stb_image.h>

#include "OnyxEngine/Debug/Logger.h"

namespace
{
	void PrepareTexture(OnyxEngine::RHI::Texture& p_texture, const void* p_data,
		OnyxEngine::Rendering::Settings::ETextureFilteringMode p_minFilter,
		OnyxEngine::Rendering::Settings::ETextureFilteringMode p_magFilter,
		OnyxEngine::Rendering::Settings::EWrapMode p_wrapS,
		OnyxEngine::Rendering::Settings::EWrapMode p_wrapT,
		uint32_t p_width,
		uint32_t p_height,
		bool p_generateMipmap
	)
	{
		p_texture.Allocate({
			.Width = p_width,
			.Height = p_height,
			.InternalFormat = OnyxEngine::Rendering::Settings::EInternalFormat::RGBA8,
			.MinFilter = p_minFilter,
			.MagFilter = p_magFilter,
			.WrapS = p_wrapS,
			.WrapT = p_wrapT,
			.GenerateMipmaps = p_generateMipmap
		});

		p_texture.Upload(p_data, OnyxEngine::Rendering::Settings::EPixelFormat::RGBA8, OnyxEngine::Rendering::Settings::EPixelType::UNSIGNED_BYTE);

		if (p_generateMipmap)
		{
			p_texture.GenerateMipmaps();
		}
	}
}

OnyxEngine::Resources::Texture* OnyxEngine::Resources::Loaders::TextureLoader::Create(
	const std::string& p_filePath,
	Rendering::Settings::ETextureFilteringMode p_minFilter,
	Rendering::Settings::ETextureFilteringMode p_magFilter,
	Rendering::Settings::EWrapMode p_wrapS,
	Rendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	int width = 0;
	int height = 0;
	int channels = 0;

	unsigned char* pixels = stbi_load(p_filePath.c_str(), &width, &height, &channels, 4);

	if (!pixels)
	{
		ONYX_LOG_ERROR("TextureLoader: failed to load '" + p_filePath + "'");

		return nullptr;
	}

	auto texture = std::make_unique<RHI::Texture>(Rendering::Settings::ETextureType::TEXTURE_2D);

	PrepareTexture(
		*texture,
		pixels,
		p_minFilter,
		p_magFilter,
		p_wrapS,
		p_wrapT,
		static_cast<uint32_t>(width),
		static_cast<uint32_t>(height),
		p_generateMipmap
	);

	stbi_image_free(pixels);

	return new Texture(p_filePath, std::move(texture));
}

OnyxEngine::Resources::Texture* OnyxEngine::Resources::Loaders::TextureLoader::CreatePixel(uint8_t p_r, uint8_t p_g, uint8_t p_b, uint8_t p_a)
{
	std::array<uint8_t, 4> colorData = { p_r, p_g, p_b, p_a };

	return CreateFromMemory(
		colorData.data(),
		1,
		1,
		Rendering::Settings::ETextureFilteringMode::NEAREST,
		Rendering::Settings::ETextureFilteringMode::NEAREST,
		Rendering::Settings::EWrapMode::REPEAT,
		Rendering::Settings::EWrapMode::REPEAT,
		false
	);
}

OnyxEngine::Resources::Texture* OnyxEngine::Resources::Loaders::TextureLoader::CreateFromMemory(
	const uint8_t* p_data,
	uint32_t p_width,
	uint32_t p_height,
	Rendering::Settings::ETextureFilteringMode p_minFilter,
	Rendering::Settings::ETextureFilteringMode p_magFilter,
	Rendering::Settings::EWrapMode p_wrapS,
	Rendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	auto texture = std::make_unique<RHI::Texture>(Rendering::Settings::ETextureType::TEXTURE_2D);

	PrepareTexture(
		*texture,
		p_data,
		p_minFilter,
		p_magFilter,
		p_wrapS,
		p_wrapT,
		p_width,
		p_height,
		p_generateMipmap
	);

	return new Texture("", std::move(texture));
}

OnyxEngine::Resources::Texture* OnyxEngine::Resources::Loaders::TextureLoader::CreateFromEncodedMemory(
	const uint8_t* p_data,
	size_t p_size,
	Rendering::Settings::ETextureFilteringMode p_minFilter,
	Rendering::Settings::ETextureFilteringMode p_magFilter,
	Rendering::Settings::EWrapMode p_wrapS,
	Rendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	int width = 0;
	int height = 0;
	int channels = 0;

	unsigned char* pixels = stbi_load_from_memory(p_data, static_cast<int>(p_size), &width, &height, &channels, 4);

	if (!pixels)
	{
		ONYX_LOG_ERROR("TextureLoader: failed to decode encoded image memory");

		return nullptr;
	}

	auto texture = std::make_unique<RHI::Texture>(Rendering::Settings::ETextureType::TEXTURE_2D);

	PrepareTexture(
		*texture,
		pixels,
		p_minFilter,
		p_magFilter,
		p_wrapS,
		p_wrapT,
		static_cast<uint32_t>(width),
		static_cast<uint32_t>(height),
		p_generateMipmap
	);

	stbi_image_free(pixels);

	return new Texture("", std::move(texture));
}

void OnyxEngine::Resources::Loaders::TextureLoader::Reload(
	Texture& p_texture,
	const std::string& p_filePath,
	Rendering::Settings::ETextureFilteringMode p_minFilter,
	Rendering::Settings::ETextureFilteringMode p_magFilter,
	Rendering::Settings::EWrapMode p_wrapS,
	Rendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	int width = 0;
	int height = 0;
	int channels = 0;

	unsigned char* pixels = stbi_load(p_filePath.c_str(), &width, &height, &channels, 4);

	if (!pixels)
	{
		ONYX_LOG_ERROR("TextureLoader: failed to reload '" + p_filePath + "'");

		return;
	}

	auto texture = std::make_unique<RHI::Texture>(Rendering::Settings::ETextureType::TEXTURE_2D);

	PrepareTexture(
		*texture,
		pixels,
		p_minFilter,
		p_magFilter,
		p_wrapS,
		p_wrapT,
		static_cast<uint32_t>(width),
		static_cast<uint32_t>(height),
		p_generateMipmap
	);

	stbi_image_free(pixels);

	p_texture.SetTexture(std::move(texture));
}

void OnyxEngine::Resources::Loaders::TextureLoader::ReloadFromMemory(
	Texture& p_texture,
	const uint8_t* p_data,
	uint32_t p_width,
	uint32_t p_height,
	Rendering::Settings::ETextureFilteringMode p_minFilter,
	Rendering::Settings::ETextureFilteringMode p_magFilter,
	Rendering::Settings::EWrapMode p_wrapS,
	Rendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	auto texture = std::make_unique<RHI::Texture>(Rendering::Settings::ETextureType::TEXTURE_2D);

	PrepareTexture(
		*texture,
		p_data,
		p_minFilter,
		p_magFilter,
		p_wrapS,
		p_wrapT,
		p_width,
		p_height,
		p_generateMipmap
	);

	p_texture.SetTexture(std::move(texture));
}

void OnyxEngine::Resources::Loaders::TextureLoader::ReloadFromEncodedMemory(
	Texture& p_texture,
	const uint8_t* p_data,
	size_t p_size,
	Rendering::Settings::ETextureFilteringMode p_minFilter,
	Rendering::Settings::ETextureFilteringMode p_magFilter,
	Rendering::Settings::EWrapMode p_wrapS,
	Rendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	int width = 0;
	int height = 0;
	int channels = 0;

	unsigned char* pixels = stbi_load_from_memory(p_data, static_cast<int>(p_size), &width, &height, &channels, 4);

	if (!pixels)
	{
		ONYX_LOG_ERROR("TextureLoader: failed to reload from encoded image memory");

		return;
	}

	auto texture = std::make_unique<RHI::Texture>(Rendering::Settings::ETextureType::TEXTURE_2D);

	PrepareTexture(
		*texture,
		pixels,
		p_minFilter,
		p_magFilter,
		p_wrapS,
		p_wrapT,
		static_cast<uint32_t>(width),
		static_cast<uint32_t>(height),
		p_generateMipmap
	);

	stbi_image_free(pixels);

	p_texture.SetTexture(std::move(texture));
}

bool OnyxEngine::Resources::Loaders::TextureLoader::Destroy(Texture*& p_textureInstance)
{
	if (p_textureInstance)
	{
		delete p_textureInstance;
		p_textureInstance = nullptr;

		return true;
	}

	return false;
}
