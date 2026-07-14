#include "OnyxUI/Widgets/SeparatorText.h"

#include "imgui.h"

OnyxUI::Widgets::SeparatorText::SeparatorText(const std::string& p_label) : Label(p_label)
{
}

void OnyxUI::Widgets::SeparatorText::DrawImplementation()
{
	ImGui::SeparatorText(Label.c_str());
}
