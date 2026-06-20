#include "OnyxEngine/UI/Widgets/Spacing.h"

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::Spacing::Spacing(uint16_t p_spaces) : Spaces(p_spaces)
{
}

void OnyxEngine::UI::Widgets::Spacing::DrawImplementation()
{
	for (uint16_t i = 0; i < Spaces; ++i)
	{
		ImGui::Spacing();
	}
}
