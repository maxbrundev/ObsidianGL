#include "OnyxEngine/UI/Widgets/InputText.h"

#include <cstring>

#include "OnyxEngine/ImGUI/imgui.h"

OnyxEngine::UI::Widgets::InputText::InputText(const std::string& p_content, const std::string& p_label) :
DataWidget(Content),
Content(p_content),
Label(p_label)
{
}

void OnyxEngine::UI::Widgets::InputText::DrawImplementation()
{
	if (Width != 0.0f)
	{
		ImGui::SetNextItemWidth(Width);
	}

	int capacity = MaxLength > 0 ? MaxLength : 256;
	if (static_cast<int>(m_buffer.size()) < capacity + 1)
	{
		m_buffer.resize(static_cast<size_t>(capacity) + 1);
	}

	std::strncpy(m_buffer.data(), Content.c_str(), static_cast<size_t>(capacity));
	m_buffer[capacity] = '\0';

	ImGuiInputTextFlags flags = ImGuiInputTextFlags_EnterReturnsTrue;
	if (SelectAllOnClick)
	{
		flags |= ImGuiInputTextFlags_AutoSelectAll;
	}

	bool enterPressed;
	if (Hint.empty())
	{
		enterPressed = ImGui::InputText((Label + m_widgetID).c_str(), m_buffer.data(), m_buffer.size(), flags);
	}
	else
	{
		enterPressed = ImGui::InputTextWithHint((Label + m_widgetID).c_str(), Hint.c_str(), m_buffer.data(), m_buffer.size(), flags);
	}

	if (std::strcmp(m_buffer.data(), Content.c_str()) != 0)
	{
		Content = m_buffer.data();
		NotifyChange();
	}

	if (enterPressed)
	{
		EnterPressedEvent.Invoke(Content);
	}
}
