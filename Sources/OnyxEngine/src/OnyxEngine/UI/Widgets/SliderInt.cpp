#include "OnyxEngine/UI/Widgets/SliderInt.h"

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::SliderInt::SliderInt(int p_min, int p_max, int p_value, const std::string& p_label, const std::string& p_format) :
DataWidget(CurrentValue),
CurrentValue(p_value),
min(p_min),
max(p_max),
label(p_label),
format(p_format)
{
	CurrentValue = p_value;
}

void OnyxEngine::UI::Widgets::SliderInt::DrawImplementation()
{
	if (width != 0.0f)
	{
		ImGui::SetNextItemWidth(width);
	}

	if (ImGui::SliderInt((label + m_widgetID).c_str(), &m_data, min, max, format.c_str()))
	{
		NotifyChange();
	}
}
