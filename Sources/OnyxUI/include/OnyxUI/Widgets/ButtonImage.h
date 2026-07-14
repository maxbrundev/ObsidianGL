#pragma once

#include <cstdint>

#include <glm/glm.hpp>

#include "OnyxRendering/Data/Color.h"

#include "OnyxUI/Widgets/AButton.h"
#include "OnyxUI/Widgets/Image.h"

namespace OnyxUI::Widgets
{
	class ButtonImage : public AButton
	{
	public:
		ButtonImage(uint32_t p_textureID = 0, const glm::vec2& p_size = glm::vec2(0.0f, 0.0f));
		virtual ~ButtonImage() override = default;

	protected:
		void DrawImplementation() override;

	public:
		TextureID TextureID;
		glm::vec2 Size;
		OnyxRendering::Data::Color BackgroundColor = OnyxRendering::Data::Color(0.0f, 0.0f, 0.0f, 0.0f);
		OnyxRendering::Data::Color TintColor = OnyxRendering::Data::Color(1.0f, 1.0f, 1.0f, 1.0f);
	};
}
