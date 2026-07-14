#include <iostream>

#include "OnyxDebug/Logger.h"

namespace
{
	constexpr const char* GetLevelPrefix(OnyxDebug::ELogLevel p_level)
	{
		switch (p_level)
		{
		case OnyxDebug::ELogLevel::LOG_INFO: return "[INFO] ";
		case OnyxDebug::ELogLevel::LOG_WARNING: return "[WARNING] ";
		case OnyxDebug::ELogLevel::LOG_ERROR: return "[ERROR] ";
		default: return "";
		}
	}

	std::ostream& GetOutputStream(OnyxDebug::ELogLevel p_level)
	{
		return p_level == OnyxDebug::ELogLevel::LOG_ERROR ? std::cerr : std::cout;
	}
}

void OnyxDebug::Logger::Log(std::string_view p_message, ELogLevel p_level)
{
	GetOutputStream(p_level) << GetLevelPrefix(p_level) << p_message << '\n';
}
