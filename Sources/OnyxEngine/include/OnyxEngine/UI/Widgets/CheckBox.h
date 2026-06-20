#pragma once
#include "OnyxEngine/UI/Widgets/DataWidget.h"

namespace OnyxEngine::UI::Widgets
{
	class CheckBox : public DataWidget<bool>
	{
	public:
		CheckBox(bool p_value = false, const std::string& p_label = "");

	protected:
		void DrawImplementation() override;

	public:
		bool Value;
		std::string Label;
	};
}
