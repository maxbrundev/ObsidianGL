#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <variant>

#include "OnyxRendering/RHI/Common/TTexture.h"
#include "OnyxRendering/RHI/Common/TRenderbuffer.h"
#include "OnyxRendering/Settings/EFramebufferAttachment.h"

namespace OnyxRendering::RHI
{
	template<EBackendType Backend, class TextureContext, class TextureHandleContext, class RenderbufferContext>
	using TFramebufferAttachment = std::variant<std::shared_ptr<TTexture<Backend, TextureContext, TextureHandleContext>>, std::shared_ptr<TRenderbuffer<Backend, RenderbufferContext>>>;

	template<EBackendType Backend, class FramebufferContext, class TextureContext, class TextureHandleContext, class RenderbufferContext>
	class TFramebuffer
	{
	public:
		using TextureType = TTexture<Backend, TextureContext, TextureHandleContext>;
		using RenderbufferType = TRenderbuffer<Backend, RenderbufferContext>;
		using Attachment = TFramebufferAttachment<Backend, TextureContext, TextureHandleContext, RenderbufferContext>;

		template<typename T>
		static constexpr bool IsSupportedAttachmentType = std::is_same_v<T, TextureType> || std::is_same_v<T, RenderbufferType>;

		TFramebuffer(std::string_view p_debugName = std::string_view{});
		~TFramebuffer();

		void Bind() const;
		void Unbind() const;

		bool Validate();
		bool IsValid() const;

		void Resize(uint16_t p_width, uint16_t p_height);

		template<class T>
		void Attach(std::shared_ptr<T> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index = 0);

		template<class T>
		void AttachLayer(std::shared_ptr<T> p_toAttach, OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index, uint32_t p_layer);

		template<class T>
		std::shared_ptr<T> GetAttachment(OnyxRendering::Settings::EFramebufferAttachment p_attachment, uint32_t p_index = 0) const;

		void SetTargetDrawBuffer(uint32_t p_index);
		void SetTargetDrawBuffer();

		void SetTargetReadBuffer(uint32_t p_index);
		void SetTargetReadBuffer();

		void BlitToBackBuffer(uint16_t p_backBufferWidth, uint16_t p_backBufferHeight) const;

		uint32_t GetID() const;

		std::pair<uint16_t, uint16_t> GetSize(OnyxRendering::Settings::EFramebufferAttachment p_attachment = OnyxRendering::Settings::EFramebufferAttachment::COLOR) const;

		const std::string& GetDebugName() const;

	protected:
		FramebufferContext m_context;
	};
}
