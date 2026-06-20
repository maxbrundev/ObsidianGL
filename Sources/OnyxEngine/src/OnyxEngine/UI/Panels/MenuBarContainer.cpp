#include "OnyxEngine/UI/Panels/MenuBarContainer.h"

void OnyxEngine::UI::Panels::MenuBarContainer::DrawMenuBar()
{
	for (const auto& widget : m_menuWidgets)
	{
		widget->Draw();
	}
}

void OnyxEngine::UI::Panels::MenuBarContainer::RemoveAllMenuWidgets()
{
	m_menuWidgets.clear();
}