#pragma once

#include <string>
#include <string_view>

#include <glm/vec4.hpp>

#include "OnyxTools/Eventing/Event.h"
#include "OnyxRendering/RHI/Common/TTextureHandle.h"
#include "OnyxRendering/Settings/EPixelFormat.h"
#include "OnyxRendering/Settings/EPixelType.h"
#include "OnyxRendering/Settings/TextureDescriptor.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class TextureContext, class TextureHandleContext>
	class TTexture final : public TTextureHandle<Backend, TextureHandleContext>
	{
	public:
		TTexture(OnyxRendering::Settings::ETextureType p_type, std::string_view p_debugName = std::string_view{});
		~TTexture();

		void Allocate(const OnyxRendering::Settings::TextureDescriptor& p_desc);

		bool IsValid() const;
		bool IsMutable() const;

		void Upload(const void* p_data, OnyxRendering::Settings::EPixelFormat p_format, OnyxRendering::Settings::EPixelType p_type);
		void UploadFace(uint32_t p_faceIndex, const void* p_data, OnyxRendering::Settings::EPixelFormat p_format, OnyxRendering::Settings::EPixelType p_type);
		void Resize(uint32_t p_width, uint32_t p_height);

		const OnyxRendering::Settings::TextureDescriptor& GetDesc() const;
		void GenerateMipmaps() const;
		void SetBorderColor(const glm::vec4& p_color);

		const std::string& GetDebugName() const;

		inline static OnyxTools::Eventing::Event<TTexture&> CreationEvent;
		inline static OnyxTools::Eventing::Event<TTexture&> DestructionEvent;

	private:
		TextureContext m_textureContext;
	};
}
