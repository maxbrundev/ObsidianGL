#include "OnyxUI/Widgets/ButtonImage.h"

#include "imgui.h"

#include "OnyxUI/Tools/Converter.h"

OnyxUI::Widgets::ButtonImage::ButtonImage(uint32_t p_textureID, const glm::vec2& p_size) : Size(p_size)
{
	TextureID.ID = p_textureID;
}

void OnyxUI::Widgets::ButtonImage::DrawImplementation()
{
	if (ImGui::ImageButton(
		m_widgetID.c_str(),
		static_cast<ImTextureID>(TextureID.ID),
		Tools::Converter::ToImVec2(Size),
		ImVec2(0.0f, 0.0f), ImVec2(1.0f, 1.0f),
		Tools::Converter::ToImVec4(BackgroundColor),
		Tools::Converter::ToImVec4(TintColor)))
	{
		ClickedEvent.Invoke();
	}
}
