#pragma once

#include <cstdint>

#include "OnyxRendering/Settings/EInternalFormat.h"
#include "OnyxRendering/Settings/EPixelFormat.h"
#include "OnyxRendering/Settings/EPixelType.h"
#include "OnyxRendering/Settings/ETextureFilteringMode.h"
#include "OnyxRendering/Settings/EWrapMode.h"

namespace OnyxRendering::Settings
{
	struct MutableTextureDescriptor
	{
		EPixelFormat Format = EPixelFormat::RGBA8;
		EPixelType Type = EPixelType::UNSIGNED_BYTE;
		const void* Data = nullptr;
	};

	struct TextureDescriptor
	{
		uint32_t Width = 0;
		uint32_t Height = 0;
		EInternalFormat InternalFormat = EInternalFormat::RGBA8;
		ETextureFilteringMode MinFilter = ETextureFilteringMode::NEAREST;
		ETextureFilteringMode MagFilter = ETextureFilteringMode::NEAREST;
		EWrapMode WrapS = EWrapMode::CLAMP_TO_EDGE;
		EWrapMode WrapT = EWrapMode::CLAMP_TO_EDGE;
		bool GenerateMipmaps = false;
		bool UseMutableStorage = false;
		MutableTextureDescriptor MutableDescriptor{};
	};
}
