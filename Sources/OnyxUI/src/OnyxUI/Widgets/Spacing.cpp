#include "OnyxUI/Widgets/Spacing.h"

#include "imgui.h"

OnyxUI::Widgets::Spacing::Spacing(uint16_t p_spaces) : Spaces(p_spaces)
{
}

void OnyxUI::Widgets::Spacing::DrawImplementation()
{
	for (uint16_t i = 0; i < Spaces; ++i)
	{
		ImGui::Spacing();
	}
}
