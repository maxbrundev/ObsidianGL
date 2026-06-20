#include "OnyxEngine/UI/Widgets/ComboBox.h"

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::ComboBox::ComboBox(int p_currentChoice) : DataWidget<int>(CurrentChoice), CurrentChoice(p_currentChoice)
{
}

void OnyxEngine::UI::Widgets::ComboBox::DrawImplementation()
{
	if (Choices.find(CurrentChoice) == Choices.end())
		CurrentChoice = Choices.begin()->first;

	if (Width != 0.0f)
	{
		ImGui::SetNextItemWidth(Width);
	}

	if (ImGui::BeginCombo(m_widgetID.c_str(), Choices[CurrentChoice].c_str()))
	{
		for (const auto& [key, value] : Choices)
		{
			bool selected = key == CurrentChoice;

			if (ImGui::Selectable(value.c_str(), selected))
			{
				if (!selected)
				{
					ImGui::SetItemDefaultFocus();
					CurrentChoice = key;
					NotifyChange();
				}
			}
		}

		ImGui::EndCombo();
	}

	Hovered = ImGui::IsItemHovered();
}
