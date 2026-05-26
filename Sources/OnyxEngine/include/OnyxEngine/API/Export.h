#pragma once

#if defined(_WIN32)
#pragma warning(disable : 4251)
#pragma warning(disable : 4275)
#if defined(ONYXENGINE_BUILD)
#define ONYXENGINE_API __declspec(dllexport)
#else
#define ONYXENGINE_API __declspec(dllimport)
#endif
#elif defined(__GNUC__) && __GNUC__ >= 4
#define ONYXENGINE_API __attribute__((visibility("default")))
#else
#define ONYXENGINE_API
#endif