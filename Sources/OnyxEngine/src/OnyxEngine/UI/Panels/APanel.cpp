#include "OnyxEngine/UI/Panels/APanel.h"

void OnyxEngine::UI::Panels::APanel::Draw()
{
	if (Enabled)
	{
		DrawImplementation();
	}
}
