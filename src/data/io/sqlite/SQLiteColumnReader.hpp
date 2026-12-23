#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <sqlite3.h>
#include <span>
#include <string>
#include <stdexcept>

namespace rhbm_gem {

static_assert(sizeof(double) == 8, "SQLite observation BLOB requires 64-bit double.");
static_assert(
    std::numeric_limits<double>::is_iec559,
    "SQLite observation BLOB requires IEEE-754 double.");

template<typename T>
struct SQLiteColumnReader
{
};

// Borrowed until the next step/reset of the statement.
template<>
struct SQLiteColumnReader<std::span<const std::byte>>
{
    static std::span<const std::byte> Get(sqlite3_stmt * stmt, int index)
    {
        if (sqlite3_column_type(stmt, index) != SQLITE_BLOB)
            throw std::invalid_argument("Expected a SQLite BLOB.");
        const auto * data = static_cast<const std::byte *>(sqlite3_column_blob(stmt, index));
        return {data, static_cast<std::size_t>(sqlite3_column_bytes(stmt, index))};
    }
};

// int 32-bits specialization
template<>
struct SQLiteColumnReader<int>
{
    static int Get(sqlite3_stmt * stmt, int index)
    {
        return sqlite3_column_int(stmt, index);
    }
};

template<>
struct SQLiteColumnReader<uint8_t>
{
    static uint8_t Get(sqlite3_stmt * stmt, int index)
    {
        return static_cast<uint8_t>(sqlite3_column_int(stmt, index));
    }
};

template<>
struct SQLiteColumnReader<uint16_t>
{
    static uint16_t Get(sqlite3_stmt * stmt, int index)
    {
        return static_cast<uint16_t>(sqlite3_column_int(stmt, index));
    }
};

// int 64-bits specialization
template<>
struct SQLiteColumnReader<int64_t>
{
    static int64_t Get(sqlite3_stmt * stmt, int index)
    {
        return sqlite3_column_int64(stmt, index);
    }
};

template<>
struct SQLiteColumnReader<uint64_t>
{
    static uint64_t Get(sqlite3_stmt * stmt, int index)
    {
        return static_cast<uint64_t>(sqlite3_column_int64(stmt, index));
    }
};

// double specialization
template<>
struct SQLiteColumnReader<double>
{
    static double Get(sqlite3_stmt * stmt, int index)
    {
        return sqlite3_column_double(stmt, index);
    }
};

// std::string specialization
template<>
struct SQLiteColumnReader<std::string>
{
    static std::string Get(sqlite3_stmt * stmt, int index)
    {
        if (sqlite3_column_type(stmt, index) == SQLITE_NULL)
        {
            return {};
        }

        const unsigned char * text{ sqlite3_column_text(stmt, index) };
        // According to sqlite3 documentation sqlite3_column_text returns a pointer to a buffer
        // that is valid until the next call to sqlite3_step() for the same statement. It may
        // return nullptr only if the column type is SQLITE_NULL, which we check above.
        // However, perform an extra safety check here just in case.
        if (!text)
        {
            return {};
        }
        return std::string(reinterpret_cast<const char*>(text), static_cast<std::size_t>(sqlite3_column_bytes(stmt,index)));
    }
};

} // namespace rhbm_gem
