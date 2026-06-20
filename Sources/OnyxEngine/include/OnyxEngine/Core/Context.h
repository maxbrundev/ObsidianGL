#pragma once

#include <memory>

#include "OnyxEngine/Context/Device.h"
#include "OnyxEngine/Context/IDisplay.h"
#include "OnyxEngine/Context/SDLDisplay.h"
#include "OnyxEngine/Context/SDLDriver.h"
#include "OnyxEngine/Context/Window.h"
#include "OnyxEngine/Context/Settings/SDLDriverSettings.h"
#include "OnyxEngine/Context/Settings/WindowSettings.h"

#include "OnyxEngine/Inputs/InputManager.h"

#include "OnyxEngine/Managers/ModelManager.h"
#include "OnyxEngine/Managers/ShaderManager.h"
#include "OnyxEngine/Managers/TextureManager.h"

#include "OnyxEngine/RHI/EBackendType.h"
#include "OnyxEngine/Rendering/Driver.h"

#include "OnyxEngine/SceneSystem/SceneManager.h"

#include "OnyxEngine/UI/Canvas.h"
#include "OnyxEngine/UI/Core/UIManager.h"

#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Core
{
	class ONYXENGINE_API Context
	{
	public:
#if defined(ONYX_BACKEND_OPENGL)
		static constexpr RHI::EBackendType DefaultBackend = RHI::EBackendType::OpenGL;
#else
		static constexpr RHI::EBackendType DefaultBackend = RHI::EBackendType::ObsidianGL;
#endif

		Context(const OnyxEngine::Context::Settings::WindowSettings& p_windowSettings, const OnyxEngine::Context::Settings::SDLDriverSettings& p_driverSettings);

		~Context() = default;

		std::unique_ptr<OnyxEngine::Context::Device> Device;
		std::unique_ptr<OnyxEngine::Context::Window> Window;
		std::unique_ptr<OnyxEngine::Context::SDLDriver> SDLDriver;
		std::unique_ptr<OnyxEngine::Context::IDisplay> Display;
		std::unique_ptr<Rendering::Driver> Driver;
		std::unique_ptr<Inputs::InputManager> InputManager;

		std::unique_ptr<Managers::ModelManager> ModelManager;
		std::unique_ptr<Managers::ShaderManager> ShaderManager;
		std::unique_ptr<Managers::TextureManager> TextureManager;

		SceneSystem::SceneManager SceneManager;

		UI::Canvas Canvas;
		std::unique_ptr<UI::Core::UIManager> UIManager;
	};
}
