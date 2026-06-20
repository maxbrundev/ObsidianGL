#pragma once

#include <cstdint>

#include <glm/glm.hpp>

#include "OnyxEngine/Data/Color.h"

#include "OnyxEngine/UI/Widgets/AButton.h"
#include "OnyxEngine/UI/Widgets/Image.h"

namespace OnyxEngine::UI::Widgets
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
		Data::Color BackgroundColor = Data::Color(0.0f, 0.0f, 0.0f, 0.0f);
		Data::Color TintColor = Data::Color(1.0f, 1.0f, 1.0f, 1.0f);
	};
}
