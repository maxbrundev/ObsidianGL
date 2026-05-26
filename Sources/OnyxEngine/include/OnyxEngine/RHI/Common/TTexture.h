#pragma once

#include <string>
#include <string_view>

#include <glm/vec4.hpp>

#include "OnyxEngine/Eventing/Event.h"
#include "OnyxEngine/RHI/Common/TTextureHandle.h"
#include "OnyxEngine/Rendering/Settings/EPixelFormat.h"
#include "OnyxEngine/Rendering/Settings/EPixelType.h"
#include "OnyxEngine/Rendering/Settings/TextureDescriptor.h"

namespace OnyxEngine::RHI
{
	template<EBackendType Backend, class TextureContext, class TextureHandleContext>
	class TTexture final : public TTextureHandle<Backend, TextureHandleContext>
	{
	public:
		TTexture(Rendering::Settings::ETextureType p_type, std::string_view p_debugName = std::string_view{});
		~TTexture();

		void Allocate(const Rendering::Settings::TextureDescriptor& p_desc);

		bool IsValid() const;
		bool IsMutable() const;

		void Upload(const void* p_data, Rendering::Settings::EPixelFormat p_format, Rendering::Settings::EPixelType p_type);
		void Resize(uint32_t p_width, uint32_t p_height);

		const Rendering::Settings::TextureDescriptor& GetDesc() const;
		void GenerateMipmaps() const;
		void SetBorderColor(const glm::vec4& p_color);

		const std::string& GetDebugName() const;

		inline static Eventing::Event<TTexture&> CreationEvent;
		inline static Eventing::Event<TTexture&> DestructionEvent;

	private:
		TextureContext m_textureContext;
	};
}
