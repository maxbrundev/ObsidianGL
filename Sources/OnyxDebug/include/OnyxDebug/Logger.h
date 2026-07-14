#pragma once

#include <string_view>

#include "OnyxDebug/ELogLevel.h"

#define ONYX_LOG(p_message) OnyxDebug::Logger::Log(p_message, OnyxDebug::ELogLevel::LOG_DEFAULT)
#define ONYX_LOG_INFO(p_message) OnyxDebug::Logger::Log(p_message, OnyxDebug::ELogLevel::LOG_INFO)
#define ONYX_LOG_WARNING(p_message) OnyxDebug::Logger::Log(p_message, OnyxDebug::ELogLevel::LOG_WARNING)
#define ONYX_LOG_ERROR(p_message) OnyxDebug::Logger::Log(p_message, OnyxDebug::ELogLevel::LOG_ERROR)

namespace OnyxDebug
{
	class Logger
	{
	public:
		Logger() = delete;

		static void Log(std::string_view p_message, ELogLevel p_level = ELogLevel::LOG_DEFAULT);
	};
}
