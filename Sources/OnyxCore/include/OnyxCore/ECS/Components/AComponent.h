#pragma once

namespace OnyxCore::ECS
{
	class Entity;
}

namespace OnyxCore::ECS::Components
{
	class AComponent
	{
	public:
		AComponent(ECS::Entity& p_owner) : Owner(p_owner) {}
		virtual ~AComponent() = default;

		virtual void OnEnable() {}
		virtual void OnDisable() {}
		virtual void OnUpdate(float p_deltaTime) {}
		virtual void OnDestroy() {}

	public:
		ECS::Entity& Owner;
	};
}
