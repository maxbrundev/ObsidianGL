#pragma once

#include "OnyxEngine/Data/Color.h"

#include "OnyxEngine/UI/Widgets/Text.h"

namespace OnyxEngine::UI::Widgets
{
	class TextColored : public Text
	{
	public:
		TextColored(const std::string& p_content = "", const Data::Color& p_color = Data::Color(1.0f, 1.0f, 1.0f, 1.0f));
		virtual ~TextColored() override = default;

	protected:
		virtual void DrawImplementation() override;

	public:
		Data::Color Color;
	};
}