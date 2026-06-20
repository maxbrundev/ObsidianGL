#include "OnyxEngine/UI/Widgets/SliderFloat.h"

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::SliderFloat::SliderFloat(float p_min, float p_max, float p_value, const std::string& p_label, const std::string& p_format) :
DataWidget(CurrentValue),
CurrentValue(p_value),
min(p_min),
max(p_max),
label(p_label),
format(p_format)
{
	CurrentValue = p_value;
}

void OnyxEngine::UI::Widgets::SliderFloat::DrawImplementation()
{
	if (width != 0.0f)
	{
		ImGui::SetNextItemWidth(width);
	}

	if (ImGui::SliderFloat((label + m_widgetID).c_str(), &m_data, min, max, format.c_str()))
	{
		NotifyChange();
	}

	DeactivatedAfterEdit = ImGui::IsItemDeactivatedAfterEdit();
}
