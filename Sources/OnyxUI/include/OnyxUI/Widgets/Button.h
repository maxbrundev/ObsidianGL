#pragma once

#include "OnyxUI/Widgets/AButton.h"

#include <string>

#include <glm/glm.hpp>

#include "OnyxRendering/Data/Color.h"

namespace OnyxUI::Widgets
{
	class Button : public AButton
	{
	public:
		Button(const std::string& p_label = "", const glm::vec2& p_size = glm::vec2(0.0f, 0.0f), bool p_disabled = false);
		virtual ~Button() override = default;

	protected:
		void DrawImplementation() override;

	public:
		std::string Label;

		glm::vec2 Size;
		glm::vec2 Position;

		OnyxRendering::Data::Color IdleBackgroundColor;
		OnyxRendering::Data::Color HoveredBackgroundColor;
		OnyxRendering::Data::Color ClickedBackgroundColor;
		OnyxRendering::Data::Color TextColor;

		bool IsPositionOverride = false;
	};
}