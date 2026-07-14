#include "OnyxUI/Widgets/TextDisabled.h"

#include "imgui.h"

OnyxUI::Widgets::TextDisabled::TextDisabled(const std::string& p_content) : Text(p_content)
{
}

void OnyxUI::Widgets::TextDisabled::DrawImplementation()
{
	ImGui::TextDisabled("%s", Content.c_str());
}
