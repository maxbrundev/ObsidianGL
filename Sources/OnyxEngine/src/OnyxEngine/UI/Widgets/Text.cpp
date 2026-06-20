#include "OnyxEngine/UI/Widgets/Text.h"

#include "OnyxEngine/ImGUI/imgui.h"


OnyxEngine::UI::Widgets::Text::Text(const std::string& p_content) : DataWidget(Content), Content(p_content)
{
}

void OnyxEngine::UI::Widgets::Text::DrawImplementation()
{
	ImGui::Text("%s", Content.c_str());
}
