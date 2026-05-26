#include "OnyxEngine/Maths/TransformNotifier.h"

OnyxEngine::Maths::TransformNotifier::NotificationHandlerID OnyxEngine::Maths::TransformNotifier::AddNotificationHandler(NotificationHandler p_notificationHandler)
{
	NotificationHandlerID handlerID = m_availableHandlerID++;
	m_notificationHandlers.emplace(handlerID, p_notificationHandler);

	return handlerID;
}

void OnyxEngine::Maths::TransformNotifier::NotifyChildren(ENotification p_notification)
{
	if (!m_notificationHandlers.empty())
	{
		for (auto const& [id, handler] : m_notificationHandlers)
			handler(p_notification);
	}
}

bool OnyxEngine::Maths::TransformNotifier::RemoveNotificationHandler(const NotificationHandlerID& p_notificationHandlerID)
{
	return m_notificationHandlers.erase(p_notificationHandlerID) != 0;
}
