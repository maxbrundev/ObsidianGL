#include "OnyxUI/Widgets/Dummy.h"

#include "imgui.h"

#include "OnyxUI/Tools/Converter.h"

OnyxUI::Widgets::Dummy::Dummy(const glm::vec2& p_size) : Size(p_size)
{
}

void OnyxUI::Widgets::Dummy::DrawImplementation()
{
	ImGui::Dummy(Tools::Converter::ToImVec2(Size));
}
