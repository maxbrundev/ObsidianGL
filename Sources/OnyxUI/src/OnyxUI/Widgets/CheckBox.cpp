#include "OnyxUI/Widgets/CheckBox.h"

#include "imgui.h"

OnyxUI::Widgets::CheckBox::CheckBox(bool p_value, const std::string& p_label) :
DataWidget<bool>(Value),
Value(p_value),
Label(p_label)
{
}

void OnyxUI::Widgets::CheckBox::DrawImplementation()
{
	bool previousValue = Value;

	ImGui::Checkbox((Label + m_widgetID).c_str(), &Value);

	if (Value != previousValue)
	{
		NotifyChange();
	}
}
