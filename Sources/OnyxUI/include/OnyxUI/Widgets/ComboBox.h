#pragma once

#include <map>

#include "OnyxUI/Widgets/DataWidget.h"

namespace OnyxUI::Widgets
{
	class ComboBox : public DataWidget<int>
	{
	public:
		ComboBox(int p_currentChoice = 0);

	protected:
		void DrawImplementation() override;

	public:
		std::map<int, std::string> Choices;
		int CurrentChoice;
		float Width = 0.0f;
		bool Hovered = false;
	};
}
