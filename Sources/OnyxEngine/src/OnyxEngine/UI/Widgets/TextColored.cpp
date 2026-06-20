
#include "OnyxEngine/UI/Widgets/TextColored.h"

#include "OnyxEngine/ImGUI/imgui.h"
#include "OnyxEngine/UI/Tools/Converter.h"

namespace OnyxEngine::UI::Widgets
{
	TextColored::TextColored(const std::string& p_content, const Data::Color& p_color)
		: Text(p_content), Color(p_color)
	{
	}

	void TextColored::DrawImplementation()
	{
		ImVec4 colorVec = UI::Tools::Converter::ToImVec4(Color);
		ImGui::TextColored(colorVec, "%s", Content.c_str());
	}
}
