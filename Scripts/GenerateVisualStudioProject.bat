@echo off

cd /d %~dp0..

set VERSION=%1
if "%VERSION%"=="" set VERSION=2026

if "%VERSION%"=="2022" set GENERATOR=Visual Studio 17 2022
if "%VERSION%"=="2024" set GENERATOR=Visual Studio 18 2024
if "%VERSION%"=="2026" set GENERATOR=Visual Studio 18 2026

if not defined GENERATOR (
    echo Unsupported Visual Studio version: %VERSION%
    echo Usage: %~nx0 [2022^|2024^|2026]
    exit /b 1
)

cmake -S . -B .build -G "%GENERATOR%" -A x64

pause
