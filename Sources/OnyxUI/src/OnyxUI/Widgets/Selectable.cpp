#include "OnyxUI/Widgets/Selectable.h"

#include "imgui.h"

OnyxUI::Widgets::Selectable::Selectable(const std::string& p_label, bool p_selected, bool p_disabled) :
DataWidget(Selected),
Label(p_label),
Selected(p_selected)
{
	Disabled = p_disabled;
}

void OnyxUI::Widgets::Selectable::DrawImplementation()
{
	if (ImGui::Selectable((Label + m_widgetID).c_str(), &Selected))
	{
		ClickedEvent.Invoke();
		NotifyChange();
	}
}
