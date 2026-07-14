#pragma once

#include "OnyxRendering/Data/Color.h"

#include "OnyxUI/Widgets/Text.h"

namespace OnyxUI::Widgets
{
	class TextColored : public Text
	{
	public:
		TextColored(const std::string& p_content = "", const OnyxRendering::Data::Color& p_color = OnyxRendering::Data::Color(1.0f, 1.0f, 1.0f, 1.0f));
		virtual ~TextColored() override = default;

	protected:
		virtual void DrawImplementation() override;

	public:
		OnyxRendering::Data::Color Color;
	};
}