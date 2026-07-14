#pragma once

#include <cstdint>
#include <memory>
#include <string>

#include "OnyxRendering/RHI/Texture.h"

namespace OnyxRendering::Resources
{
	namespace Loaders { class TextureLoader; }

	class Texture
	{
		friend class Loaders::TextureLoader;

	public:
		RHI::Texture& GetTexture();

	private:
		Texture(const std::string p_path, std::unique_ptr<RHI::Texture>&& p_texture);
		~Texture() = default;
		void SetTexture(std::unique_ptr<RHI::Texture>&& p_texture);

	public:
		const std::string path;

	private:
		std::unique_ptr<RHI::Texture> m_texture;
	};
}
