#include "OnyxUI/Widgets/Image.h"

#include "imgui.h"

OnyxUI::Widgets::Image::Image(uint32_t p_textureID, const glm::vec2& p_size)
: Size(p_size)
{
	TextureID.ID = p_textureID;
}

void OnyxUI::Widgets::Image::DrawImplementation()
{
	ImGui::Image(TextureID.Raw, ImVec2(Size.x, Size.y));
}
