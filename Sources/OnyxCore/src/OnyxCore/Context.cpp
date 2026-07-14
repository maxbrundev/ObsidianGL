#include "OnyxCore/Context.h"

#include <SDL3/SDL.h>

#include "OnyxWindowing/Context/OpenGLDisplay.h"
#include "OnyxCore/Global/ServiceLocator.h"
#include "OnyxUI/UIIL/SDL3GLBackend.h"
#include "OnyxUI/UIIL/SDL3RendererBackend.h"

OnyxCore::Context::Context(const OnyxWindowing::Context::Settings::WindowSettings& p_windowSettings, const OnyxWindowing::Context::Settings::SDLDriverSettings& p_driverSettings)
{
	Device = std::make_unique<OnyxWindowing::Context::Device>();

	OnyxWindowing::Context::Settings::WindowSettings windowSettings = p_windowSettings;

	if constexpr (DefaultBackend == OnyxRendering::RHI::EBackendType::OpenGL)
	{
		SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 4);
		SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 5);
		SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_CORE);
		SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1);
		SDL_GL_SetAttribute(SDL_GL_DEPTH_SIZE, 24);
		windowSettings.ExtraFlags |= SDL_WINDOW_OPENGL;
	}

	Window = std::make_unique<OnyxWindowing::Context::Window>(*Device, windowSettings);

	if constexpr (DefaultBackend == OnyxRendering::RHI::EBackendType::ObsidianGL)
	{
		SDLDriver = std::make_unique<OnyxWindowing::Context::SDLDriver>(*Window, p_driverSettings);
		Display = std::make_unique<OnyxWindowing::Context::SDLDisplay>(*SDLDriver, p_windowSettings.Width, p_windowSettings.Height);
	}
	else
	{
		Display = std::make_unique<OnyxWindowing::Context::OpenGLDisplay>(Window->GetSDLWindow(), p_windowSettings.Width, p_windowSettings.Height);
	}

	Window->ResizeEvent.AddListener([this](uint32_t p_width, uint32_t p_height)
		{
			Display->Resize(static_cast<uint16_t>(p_width), static_cast<uint16_t>(p_height));
		});

	OnyxRendering::Settings::DriverSettings driverSettings;
	Driver = std::make_unique<OnyxRendering::Driver>(driverSettings);
	InputManager = std::make_unique<OnyxWindowing::Inputs::InputManager>(*Device, *Window);

	ModelManager = std::make_unique<Managers::ModelManager>();
	TextureManager = std::make_unique<Managers::TextureManager>();
	ShaderManager = std::make_unique<Managers::ShaderManager>(*Driver);
	MaterialManager = std::make_unique<Managers::MaterialManager>();

	const char* basePath = SDL_GetBasePath();
	const std::string assetsBase = basePath ? basePath : "";
	const std::string projectAssets = assetsBase + "Resources/Assets/";
	const std::string engineAssets = assetsBase + "Resources/Engine/";

	Managers::ModelManager::ProvideAssetPaths(projectAssets, engineAssets);
	Managers::TextureManager::ProvideAssetPaths(projectAssets, engineAssets);
	Managers::ShaderManager::ProvideAssetPaths(projectAssets, engineAssets);
	Managers::MaterialManager::ProvideAssetPaths(projectAssets, engineAssets);

	OnyxCore::Global::ServiceLocator::Provide(*Window);
	OnyxCore::Global::ServiceLocator::Provide(*InputManager);
	OnyxCore::Global::ServiceLocator::Provide(*Driver);
	OnyxCore::Global::ServiceLocator::Provide(*ModelManager);
	OnyxCore::Global::ServiceLocator::Provide(*TextureManager);
	OnyxCore::Global::ServiceLocator::Provide(*ShaderManager);
	OnyxCore::Global::ServiceLocator::Provide(*MaterialManager);

	if constexpr (DefaultBackend == OnyxRendering::RHI::EBackendType::OpenGL)
	{
		UIManager = std::make_unique<OnyxUI::Core::UIManager>(
			std::make_unique<OnyxUI::UIIL::SDL3GLBackend>(Window->GetSDLWindow()));
	}
	else
	{
		UIManager = std::make_unique<OnyxUI::Core::UIManager>(
			std::make_unique<OnyxUI::UIIL::SDL3RendererBackend>(Window->GetSDLWindow(), SDLDriver->GetRenderer()));
	}

	UIManager->SetCanvas(Canvas);
}

OnyxCore::Context::~Context()
{
	MaterialManager->UnloadResources();
	ModelManager->UnloadResources();
	TextureManager->UnloadResources();
	ShaderManager->UnloadResources();
}
