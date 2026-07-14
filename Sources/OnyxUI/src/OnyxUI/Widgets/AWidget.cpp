#include "OnyxUI/Widgets/AWidget.h"

#include "imgui.h"

uint64_t OnyxUI::Widgets::AWidget::WIDGET_ID_INCREMENT = 0;

OnyxUI::Widgets::AWidget::AWidget()
{
	m_widgetID = "##" + std::to_string(WIDGET_ID_INCREMENT++);
}

void OnyxUI::Widgets::AWidget::Draw()
{
	if (Enabled)
	{
		if (Disabled)
		{
			ImGui::BeginDisabled();
		}

		DrawImplementation();

		if (!Tooltip.empty() && ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
		{
			ImGui::SetTooltip("%s", Tooltip.c_str());
		}

		if (Disabled)
		{
			ImGui::EndDisabled();
		}

		ExecuteBehaviors();

		if (!LineBreak)
		{
			ImGui::SameLine();
		}
	}
}

void OnyxUI::Widgets::AWidget::LinkTo(const AWidget& p_widget)
{
	m_widgetID = p_widget.m_widgetID;
}

void OnyxUI::Widgets::AWidget::Destroy()
{
	m_destroyed = true;
}

bool OnyxUI::Widgets::AWidget::IsDestroyed() const
{
	return m_destroyed;
}

void OnyxUI::Widgets::AWidget::SetParent(WidgetContainer* p_parent)
{
	m_parent = p_parent;
}

bool OnyxUI::Widgets::AWidget::HasParent() const
{
	return m_parent != nullptr;
}

OnyxUI::Widgets::WidgetContainer* OnyxUI::Widgets::AWidget::GetParent() const
{
	return m_parent;
}

void OnyxUI::Widgets::AWidget::AddBehavior(std::function<void()> p_behavior)
{
	m_behaviors.push_back(p_behavior);
}

void OnyxUI::Widgets::AWidget::ExecuteBehaviors()
{
	for (auto& behavior : m_behaviors)
	{
		behavior();
	}
}
