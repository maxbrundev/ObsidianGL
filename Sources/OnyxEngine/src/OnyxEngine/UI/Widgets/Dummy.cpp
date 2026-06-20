#include "OnyxEngine/UI/Widgets/Dummy.h"

#include "OnyxEngine/ImGUI/imgui.h"

#include "OnyxEngine/UI/Tools/Converter.h"

OnyxEngine::UI::Widgets::Dummy::Dummy(const glm::vec2& p_size) : Size(p_size)
{
}

void OnyxEngine::UI::Widgets::Dummy::DrawImplementation()
{
	ImGui::Dummy(Tools::Converter::ToImVec2(Size));
}
