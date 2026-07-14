#include "OnyxRendering/Resources/Loaders/TextureLoader.h"

#include <array>
#include <memory>

#define STB_IMAGE_IMPLEMENTATION
#include <stb_image/stb_image.h>

#include "OnyxDebug/Logger.h"

namespace
{
	void PrepareTexture(OnyxRendering::RHI::Texture& p_texture, const void* p_data,
		OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
		OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
		OnyxRendering::Settings::EWrapMode p_wrapS,
		OnyxRendering::Settings::EWrapMode p_wrapT,
		uint32_t p_width,
		uint32_t p_height,
		bool p_generateMipmap
	)
	{
		p_texture.Allocate({
			.Width = p_width,
			.Height = p_height,
			.InternalFormat = OnyxRendering::Settings::EInternalFormat::RGBA8,
			.MinFilter = p_minFilter,
			.MagFilter = p_magFilter,
			.WrapS = p_wrapS,
			.WrapT = p_wrapT,
			.GenerateMipmaps = p_generateMipmap
		});

		p_texture.Upload(p_data, OnyxRendering::Settings::EPixelFormat::RGBA8, OnyxRendering::Settings::EPixelType::UNSIGNED_BYTE);

		if (p_generateMipmap)
		{
			p_texture.GenerateMipmaps();
		}
	}
}

OnyxRendering::Resources::Texture* OnyxRendering::Resources::Loaders::TextureLoader::Create(
	const std::string& p_filePath,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
	bool p_flipVertically,
	bool p_generateMipmap
)
{
	int width = 0;
	int height = 0;
	int channels = 0;

	stbi_set_flip_vertically_on_load(p_flipVertically);

	unsigned char* pixels = stbi_load(p_filePath.c_str(), &width, &height, &channels, 4);

	if (!pixels)
	{
		ONYX_LOG_ERROR("TextureLoader: failed to load '" + p_filePath + "'");

		return nullptr;
	}

	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_2D);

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

OnyxRendering::Resources::Texture* OnyxRendering::Resources::Loaders::TextureLoader::CreateCubemap(
	const std::array<std::string, 6>& p_facePaths,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	int width = 0;
	int height = 0;
	int channels = 0;

	std::array<unsigned char*, 6> facePixels = {};

	for (uint32_t face = 0; face < 6; ++face)
	{
		facePixels[face] = stbi_load(p_facePaths[face].c_str(), &width, &height, &channels, 4);

		if (!facePixels[face])
		{
			ONYX_LOG_ERROR("TextureLoader: failed to load cubemap face '" + p_facePaths[face] + "'");

			for (uint32_t loaded = 0; loaded < face; ++loaded)
			{
				stbi_image_free(facePixels[loaded]);
			}

			return nullptr;
		}
	}

	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_CUBE);

	texture->Allocate({
		.Width = static_cast<uint32_t>(width),
		.Height = static_cast<uint32_t>(height),
		.InternalFormat = OnyxRendering::Settings::EInternalFormat::RGBA8,
		.MinFilter = p_minFilter,
		.MagFilter = p_magFilter,
		.WrapS = p_wrapS,
		.WrapT = p_wrapT,
		.GenerateMipmaps = p_generateMipmap
	});

	for (uint32_t face = 0; face < 6; ++face)
	{
		texture->UploadFace(face, facePixels[face], OnyxRendering::Settings::EPixelFormat::RGBA8, OnyxRendering::Settings::EPixelType::UNSIGNED_BYTE);
		stbi_image_free(facePixels[face]);
	}

	if (p_generateMipmap)
	{
		texture->GenerateMipmaps();
	}

	return new Texture("", std::move(texture));
}

OnyxRendering::Resources::Texture* OnyxRendering::Resources::Loaders::TextureLoader::CreatePixel(uint8_t p_r, uint8_t p_g, uint8_t p_b, uint8_t p_a)
{
	std::array<uint8_t, 4> colorData = { p_r, p_g, p_b, p_a };

	return CreateFromMemory(
		colorData.data(),
		1,
		1,
		OnyxRendering::Settings::ETextureFilteringMode::NEAREST,
		OnyxRendering::Settings::ETextureFilteringMode::NEAREST,
		OnyxRendering::Settings::EWrapMode::REPEAT,
		OnyxRendering::Settings::EWrapMode::REPEAT,
		false
	);
}

OnyxRendering::Resources::Texture* OnyxRendering::Resources::Loaders::TextureLoader::CreateFromMemory(
	const uint8_t* p_data,
	uint32_t p_width,
	uint32_t p_height,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_2D);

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

OnyxRendering::Resources::Texture* OnyxRendering::Resources::Loaders::TextureLoader::CreateFromEncodedMemory(
	const uint8_t* p_data,
	size_t p_size,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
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

	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_2D);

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

void OnyxRendering::Resources::Loaders::TextureLoader::Reload(
	Texture& p_texture,
	const std::string& p_filePath,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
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

	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_2D);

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

void OnyxRendering::Resources::Loaders::TextureLoader::ReloadFromMemory(
	Texture& p_texture,
	const uint8_t* p_data,
	uint32_t p_width,
	uint32_t p_height,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
	bool p_generateMipmap
)
{
	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_2D);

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

void OnyxRendering::Resources::Loaders::TextureLoader::ReloadFromEncodedMemory(
	Texture& p_texture,
	const uint8_t* p_data,
	size_t p_size,
	OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
	OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
	OnyxRendering::Settings::EWrapMode p_wrapS,
	OnyxRendering::Settings::EWrapMode p_wrapT,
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

	auto texture = std::make_unique<RHI::Texture>(OnyxRendering::Settings::ETextureType::TEXTURE_2D);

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

bool OnyxRendering::Resources::Loaders::TextureLoader::Destroy(Texture*& p_textureInstance)
{
	if (p_textureInstance)
	{
		delete p_textureInstance;
		p_textureInstance = nullptr;

		return true;
	}

	return false;
}
