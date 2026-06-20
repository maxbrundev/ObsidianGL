#include "OnyxEngine/UI/Widgets/ButtonImage.h"

#include "OnyxEngine/ImGUI/imgui.h"

#include "OnyxEngine/UI/Tools/Converter.h"

OnyxEngine::UI::Widgets::ButtonImage::ButtonImage(uint32_t p_textureID, const glm::vec2& p_size) : Size(p_size)
{
	TextureID.ID = p_textureID;
}

void OnyxEngine::UI::Widgets::ButtonImage::DrawImplementation()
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
