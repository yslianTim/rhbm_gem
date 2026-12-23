#include <gtest/gtest.h>
#include <filesystem>

#include <rhbm_gem/utils/domain/FilePathHelper.hpp>

TEST(FilePathHelperTest, PathWithExtensionReturnsExtension)
{
    std::filesystem::path path{ "file.txt" };
    EXPECT_EQ(".txt", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, UppercaseExtensionIsNormalizedToLowercase)
{
    std::filesystem::path path{ "MODEL.MRC" };
    EXPECT_EQ(".mrc", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, PathWithoutExtensionReturnsEmptyString)
{
    std::filesystem::path path{ "file" };
    EXPECT_EQ("", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, PathWithMultipleExtensionsReturnsLastExtension)
{
    std::filesystem::path path{ "archive.tar.gz" };
    EXPECT_EQ(".gz", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, PathEndingWithDotReturnsDot)
{
    std::filesystem::path path{ "file." };
    EXPECT_EQ(".", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, HiddenFileReturnsFullNameAsExtension)
{
    std::filesystem::path path{ ".gitignore" };
    EXPECT_EQ(".gitignore", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, HiddenFileWithExtensionReturnsExtension)
{
    std::filesystem::path path{ ".bashrc.backup" };
    EXPECT_EQ(".backup", rhbm_gem::path_helper::GetExtension(path));
}

TEST(FilePathHelperTest, PathWithoutTrailingSlashAppendsSeparator)
{
    const std::filesystem::path input{ "some/path" };
    std::string expected{ "some/path" };
    expected.push_back(std::filesystem::path::preferred_separator);
    EXPECT_EQ(expected, rhbm_gem::path_helper::EnsureTrailingSlash(input));
}

TEST(FilePathHelperTest, PathWithTrailingSeparatorRemainsUnchanged)
{
    std::string path_with_sep{ "some/path" };
    path_with_sep.push_back(std::filesystem::path::preferred_separator);
    const std::filesystem::path input{ path_with_sep };
    EXPECT_EQ(path_with_sep, rhbm_gem::path_helper::EnsureTrailingSlash(input));
}

TEST(FilePathHelperTest, RootPathRemainsSingleSlash)
{
    const std::filesystem::path input{ "/" };
    EXPECT_EQ("/", rhbm_gem::path_helper::EnsureTrailingSlash(input));
}

TEST(FilePathHelperTest, PathEndingWithBackslashRemainsUnchanged)
{
    const std::filesystem::path input{ R"(C:\temp\)" };
    EXPECT_EQ(R"(C:\temp\)", rhbm_gem::path_helper::EnsureTrailingSlash(input));
}

TEST(FilePathHelperTest, EmptyPathRemainsEmpty)
{
    const std::filesystem::path input{};
    EXPECT_TRUE(rhbm_gem::path_helper::EnsureTrailingSlash(input).empty());
}
