#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

#include "OnyxEngine/Resources/Texture.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources::Loaders
{
	class ONYXENGINE_API TextureLoader
	{
	public:
		TextureLoader() = delete;

		static Texture* Create(
			const std::string& p_filePath,
			Rendering::Settings::ETextureFilteringMode p_minFilter,
			Rendering::Settings::ETextureFilteringMode p_magFilter,
			Rendering::Settings::EWrapMode p_wrapS,
			Rendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static Texture* CreatePixel(uint8_t p_r, uint8_t p_g, uint8_t p_b, uint8_t p_a);

		static Texture* CreateFromMemory(
			const uint8_t* p_data,
			uint32_t p_width,
			uint32_t p_height,
			Rendering::Settings::ETextureFilteringMode p_minFilter,
			Rendering::Settings::ETextureFilteringMode p_magFilter,
			Rendering::Settings::EWrapMode p_wrapS,
			Rendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static Texture* CreateFromEncodedMemory(
			const uint8_t* p_data,
			size_t p_size,
			Rendering::Settings::ETextureFilteringMode p_minFilter,
			Rendering::Settings::ETextureFilteringMode p_magFilter,
			Rendering::Settings::EWrapMode p_wrapS,
			Rendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static void Reload(
			Texture& p_texture,
			const std::string& p_filePath,
			Rendering::Settings::ETextureFilteringMode p_minFilter,
			Rendering::Settings::ETextureFilteringMode p_magFilter,
			Rendering::Settings::EWrapMode p_wrapS,
			Rendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static void ReloadFromMemory(
			Texture& p_texture,
			const uint8_t* p_data,
			uint32_t p_width,
			uint32_t p_height,
			Rendering::Settings::ETextureFilteringMode p_minFilter,
			Rendering::Settings::ETextureFilteringMode p_magFilter,
			Rendering::Settings::EWrapMode p_wrapS,
			Rendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static void ReloadFromEncodedMemory(
			Texture& p_texture,
			const uint8_t* p_data,
			size_t p_size,
			Rendering::Settings::ETextureFilteringMode p_minFilter,
			Rendering::Settings::ETextureFilteringMode p_magFilter,
			Rendering::Settings::EWrapMode p_wrapS,
			Rendering::Settings::EWrapMode p_wrapT,
			bool p_generateMipmap
		);

		static bool Destroy(Texture*& p_textureInstance);
	};
}
