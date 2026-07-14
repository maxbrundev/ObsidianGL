#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>

#include "OnyxRendering/Resources/Texture.h"

namespace OnyxRendering::Resources::Loaders
{
	class TextureLoader
	{
	public:
		TextureLoader() = delete;

		static Texture* Create(
			const std::string& p_filePath,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_flipVertically,
			bool p_generateMipmap
		);

		static Texture* CreatePixel(uint8_t p_r, uint8_t p_g, uint8_t p_b, uint8_t p_a);

		static Texture* CreateCubemap(
			const std::array<std::string, 6>& p_facePaths,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static Texture* CreateFromMemory(
			const uint8_t* p_data,
			uint32_t p_width,
			uint32_t p_height,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static Texture* CreateFromEncodedMemory(
			const uint8_t* p_data,
			size_t p_size,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static void Reload(
			Texture& p_texture,
			const std::string& p_filePath,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static void ReloadFromMemory(
			Texture& p_texture,
			const uint8_t* p_data,
			uint32_t p_width,
			uint32_t p_height,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static void ReloadFromEncodedMemory(
			Texture& p_texture,
			const uint8_t* p_data,
			size_t p_size,
			OnyxRendering::Settings::ETextureFilteringMode p_minFilter,
			OnyxRendering::Settings::ETextureFilteringMode p_magFilter,
			OnyxRendering::Settings::EWrapMode p_wrapS,
			OnyxRendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static bool Destroy(Texture*& p_textureInstance);
	};
}
