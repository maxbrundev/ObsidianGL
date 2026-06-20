#include "OnyxEngine/UI/Widgets/TextDisabled.h"

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::TextDisabled::TextDisabled(const std::string& p_content) : Text(p_content)
{
}

void OnyxEngine::UI::Widgets::TextDisabled::DrawImplementation()
{
	ImGui::TextDisabled("%s", Content.c_str());
}
