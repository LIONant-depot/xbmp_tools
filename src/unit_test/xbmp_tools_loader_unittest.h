// The standard loader (LoadSTDImage) with grey pictures (2026-12-31: a grey colour picture drew red): a grey PNG stays one channel (R8, the
// texture compiler widens it), a grey PNG with transparency becomes four channels with the grey in all three (it was called R5G6B5)
#pragma once
#include <cstdio>
#include <filesystem>
namespace xbmp::tools::loader::unit_test
{
    inline int Test() noexcept
    {
        // 2 x 2 PNGs, made by tools/xbmp_tools_test.py's own small writer: grey 10, 100, 200, 255; grey and alpha (10,20) (100,40) (200,60) (255,80)
        static const unsigned char s_GreyPng[] = { 137, 80, 78, 71, 13, 10, 26, 10, 0, 0, 0, 13, 73, 72, 68, 82, 0, 0, 0, 2, 0, 0, 0, 2, 8, 0, 0, 0, 0, 87, 221, 82, 248, 0, 0, 0, 14, 73, 68, 65, 84, 120, 156, 99, 224, 74, 97, 56, 241, 31, 0, 4, 87, 2, 54, 31, 12, 26, 199, 0, 0, 0, 0, 73, 69, 78, 68, 174, 66, 96, 130 };
        static const unsigned char s_GreyAlphaPng[] = { 137, 80, 78, 71, 13, 10, 26, 10, 0, 0, 0, 13, 73, 72, 68, 82, 0, 0, 0, 2, 0, 0, 0, 2, 8, 4, 0, 0, 0, 216, 191, 197, 175, 0, 0, 0, 18, 73, 68, 65, 84, 120, 156, 99, 224, 18, 73, 209, 96, 56, 97, 243, 63, 0, 0, 10, 210, 2, 254, 139, 28, 245, 51, 0, 0, 0, 0, 73, 69, 78, 68, 174, 66, 96, 130 };
        int Failures = 0;
        const auto Check = [&](bool b, const char* p) { if (!b) { std::printf("FAIL loader: %s\n", p); ++Failures; } };
        const auto Load = [&](const unsigned char* p, std::size_t n, const wchar_t* Name, xbitmap& B) -> bool
        {
            const auto Path = std::filesystem::temp_directory_path() / Name;
            if (FILE* f = nullptr; _wfopen_s(&f, Path.c_str(), L"wb") == 0 && f) { std::fwrite(p, 1, n, f); std::fclose(f); } else return false;
            const bool bOk = !LoadSTDImage(B, Path.wstring());
            std::error_code Ec; std::filesystem::remove(Path, Ec);
            return bOk;
        };
        {
            xbitmap B;
            Check(Load(s_GreyPng, sizeof(s_GreyPng), L"xbmp_tools_test_grey.png", B), "the grey PNG loads");
            Check(B.getFormat() == xbitmap::format::R8, "a grey PNG is one channel (R8)");
            const auto* p = B.getMip<std::uint8_t>(0).data();
            Check(p[0] == 10 && p[1] == 100 && p[2] == 200 && p[3] == 255, "a grey PNG's values");
        }
        {
            xbitmap B;
            Check(Load(s_GreyAlphaPng, sizeof(s_GreyAlphaPng), L"xbmp_tools_test_grey_alpha.png", B), "the grey and alpha PNG loads");
            Check(B.getFormat() == xbitmap::format::R8G8B8A8, "a grey and alpha PNG is four channels (was R5G6B5)");
            const auto* p = B.getMip<std::uint8_t>(0).data();
            const unsigned char G[] = { 10, 100, 200, 255 }, A[] = { 20, 40, 60, 80 };
            bool b = true;
            for (int i = 0; i < 4; ++i) b = b && p[i * 4] == G[i] && p[i * 4 + 1] == G[i] && p[i * 4 + 2] == G[i] && p[i * 4 + 3] == A[i];
            Check(b, "a grey and alpha PNG: the grey in all three channels, its alpha kept");
        }
        std::printf("loader: %s (%d failed)\n", Failures ? "FAIL" : "ok", Failures);
        return Failures;
    }
}
