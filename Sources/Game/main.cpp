#define SDL_MAIN_USE_CALLBACKS 1

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>


#include "Game/Core/Application.h"

Game::Core::Application application;

SDL_AppResult SDL_AppInit(void** p_appState, int, char**)
{
	if (!application.Initialize())
	{
		return SDL_APP_FAILURE;
	}

	*p_appState = &application;

	return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppEvent(void*, SDL_Event* p_event)
{
	if (p_event->type == SDL_EVENT_QUIT)
	{
		return SDL_APP_SUCCESS;
	}

	application.OnEvent(*p_event);

	return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppIterate(void*)
{
	bool running = application.Iterate();

	return running ? SDL_APP_CONTINUE : SDL_APP_SUCCESS;
}

void SDL_AppQuit(void*, SDL_AppResult)
{
	application.Shutdown();
}
