#include "OnyxEngine/UI/Widgets/SeparatorText.h"

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::SeparatorText::SeparatorText(const std::string& p_label) : Label(p_label)
{
}

void OnyxEngine::UI::Widgets::SeparatorText::DrawImplementation()
{
	ImGui::SeparatorText(Label.c_str());
}
