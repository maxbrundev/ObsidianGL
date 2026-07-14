#include "OnyxUI/Widgets/Text.h"

#include "imgui.h"


OnyxUI::Widgets::Text::Text(const std::string& p_content) : DataWidget(Content), Content(p_content)
{
}

void OnyxUI::Widgets::Text::DrawImplementation()
{
	ImGui::Text("%s", Content.c_str());
}
