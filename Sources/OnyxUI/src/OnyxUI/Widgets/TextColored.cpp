
#include "OnyxUI/Widgets/TextColored.h"

#include "imgui.h"
#include "OnyxUI/Tools/Converter.h"

namespace OnyxUI::Widgets
{
	TextColored::TextColored(const std::string& p_content, const OnyxRendering::Data::Color& p_color)
		: Text(p_content), Color(p_color)
	{
	}

	void TextColored::DrawImplementation()
	{
		ImVec4 colorVec = OnyxUI::Tools::Converter::ToImVec4(Color);
		ImGui::TextColored(colorVec, "%s", Content.c_str());
	}
}
