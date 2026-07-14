#pragma once

#include <cstdint>

constexpr uint16_t OGL_TRIANGLES = 0x0001;
constexpr uint16_t OGL_QUADS = 0x0002;
constexpr uint16_t OGL_TRIANGLE_STRIP = 0x0003;
constexpr uint16_t OGL_TRIANGLE_FAN = 0x0004;
constexpr uint16_t OGL_LINES = 0x0005;
constexpr uint16_t OGL_POINTS = 0x0006;

constexpr uint8_t OGL_DEPTH_TEST = 0x01;
constexpr uint8_t OGL_CULL_FACE = 0x02;
constexpr uint8_t OGL_DEPTH_WRITE = 0x04;
constexpr uint8_t OGL_BLEND = 0x08;
constexpr uint8_t OGL_ALPHA_TEST = 0x10;

constexpr uint16_t OGL_BACK = 0x0001;
constexpr uint16_t OGL_FRONT = 0x0002;
constexpr uint16_t OGL_FRONT_AND_BACK = 0x0003;
constexpr uint16_t OGL_CW = 0x0900;
constexpr uint16_t OGL_CCW = 0x0901;

constexpr uint16_t OGL_FILL = 0x1B00;
constexpr uint16_t OGL_LINE = 0x1B01;
constexpr uint16_t OGL_POINT = 0x1B02;

constexpr uint8_t OGL_COLOR_BUFFER_BIT = 0x01;
constexpr uint8_t OGL_DEPTH_BUFFER_BIT = 0x02;

constexpr uint16_t OGL_TEXTURE_MAG_FILTER = 0x2800;
constexpr uint16_t OGL_TEXTURE_MIN_FILTER = 0x2801;
constexpr uint16_t OGL_TEXTURE_WRAP_S = 0x2802;
constexpr uint16_t OGL_TEXTURE_WRAP_T = 0x2803;
constexpr uint16_t OGL_NEAREST = 0x2600;
constexpr uint16_t OGL_LINEAR = 0x2601;
constexpr uint16_t OGL_NEAREST_MIPMAP_NEAREST = 0x2700;
constexpr uint16_t OGL_LINEAR_MIPMAP_NEAREST = 0x2701;
constexpr uint16_t OGL_NEAREST_MIPMAP_LINEAR = 0x2702;
constexpr uint16_t OGL_LINEAR_MIPMAP_LINEAR = 0x2703;
constexpr uint16_t OGL_REPEAT = 0x2901;
constexpr uint16_t OGL_CLAMP_TO_EDGE = 0x812F;
constexpr uint16_t OGL_CLAMP_TO_BORDER = 0x812D;
constexpr uint16_t OGL_MIRRORED_REPEAT = 0x8370;
constexpr uint16_t OGL_MIRROR_CLAMP_TO_EDGE = 0x8743;

constexpr uint16_t OGL_DEPTH_COMPONENT = 0x1902;
constexpr uint16_t OGL_RGB = 0x1907;
constexpr uint16_t OGL_RGBA = 0x1908;

constexpr uint16_t OGL_NEVER = 0x0200;
constexpr uint16_t OGL_LESS = 0x0201;
constexpr uint16_t OGL_EQUAL = 0x0202;
constexpr uint16_t OGL_LEQUAL = 0x0203;
constexpr uint16_t OGL_GREATER = 0x0204;
constexpr uint16_t OGL_NOTEQUAL = 0x0205;
constexpr uint16_t OGL_GEQUAL = 0x0206;
constexpr uint16_t OGL_ALWAYS = 0x0207;

constexpr uint16_t OGL_ZERO = 0;
constexpr uint16_t OGL_ONE = 1;
constexpr uint16_t OGL_SRC_COLOR = 0x0300;
constexpr uint16_t OGL_ONE_MINUS_SRC_COLOR = 0x0301;
constexpr uint16_t OGL_SRC_ALPHA = 0x0302;
constexpr uint16_t OGL_ONE_MINUS_SRC_ALPHA = 0x0303;
constexpr uint16_t OGL_DST_ALPHA = 0x0304;
constexpr uint16_t OGL_ONE_MINUS_DST_ALPHA = 0x0305;
constexpr uint16_t OGL_DST_COLOR = 0x0306;
constexpr uint16_t OGL_ONE_MINUS_DST_COLOR = 0x0307;
constexpr uint16_t OGL_SRC_ALPHA_SATURATE = 0x0308;

constexpr uint16_t OGL_BUFFER_UNKNOWN = 0x0000;
constexpr uint16_t OGL_BUFFER_VERTEX = 0x8892;
constexpr uint16_t OGL_BUFFER_INDEX = 0x8893;
constexpr uint16_t OGL_BUFFER_UNIFORM = 0x8A11;
constexpr uint16_t OGL_BUFFER_SHADER_STORAGE = 0x90D2;

constexpr uint16_t OGL_STATIC_DRAW = 0x88E4;
constexpr uint16_t OGL_DYNAMIC_DRAW = 0x88E8;
constexpr uint16_t OGL_STREAM_DRAW = 0x88E0;

constexpr uint16_t OGL_TEXTURE_2D = 0x0DE1;
constexpr uint16_t OGL_TEXTURE_CUBE_MAP = 0x8513;

constexpr uint16_t OGL_VERTEX_SHADER = 0x8B31;
constexpr uint16_t OGL_FRAGMENT_SHADER = 0x8B30;

constexpr uint16_t OGL_RGBA8 = 0x8058;
constexpr uint16_t OGL_DEPTH24 = 0x81A6;
constexpr uint16_t OGL_DEPTH24_STENCIL8 = 0x88F0;

constexpr uint16_t OGL_COLOR_ATTACHMENT0 = 0x8CE0;
constexpr uint16_t OGL_DEPTH_ATTACHMENT = 0x8D00;
constexpr uint16_t OGL_STENCIL_ATTACHMENT = 0x8D20;
constexpr uint16_t OGL_DEPTH_STENCIL_ATTACHMENT = 0x821A;

constexpr uint16_t OGL_UNSIGNED_BYTE = 0x1401;
constexpr uint16_t OGL_FLOAT_TYPE = 0x1406;

constexpr uint8_t OGL_MAX_TEXTURE_UNITS = 16;
constexpr uint8_t OGL_MAX_UNIFORM_SLOTS = 16;
constexpr uint8_t OGL_MAX_VARYING_SLOTS = 8;
constexpr uint32_t OGL_MAX_VARYING_FLOATS = 32;
