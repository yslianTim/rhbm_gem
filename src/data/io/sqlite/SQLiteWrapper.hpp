#pragma once

#include <cstddef>
#include <exception>
#include <filesystem>
#include <string>

#include "SQLiteBinder.hpp"
#include "SQLiteColumnReader.hpp"
#include <rhbm_gem/utils/domain/Logger.hpp>

namespace rhbm_gem {

class SQLiteWrapper
{
    sqlite3 * m_database_ptr;
    sqlite3_stmt * m_statement_ptr;

public:
    /**
     * @brief Helper class to ensure prepared statements are finalized.
     */
    class StatementGuard
    {
        SQLiteWrapper & m_db;

    public:
        explicit StatementGuard(SQLiteWrapper & db) : m_db{ db } {}
        ~StatementGuard() { m_db.Finalize(); }

        StatementGuard(const StatementGuard &) = delete;
        StatementGuard & operator=(const StatementGuard &) = delete;
    };

    /**
     * @brief Helper class to manage transactions using RAII.
     */
    class TransactionGuard
    {
        SQLiteWrapper & m_db;
        int m_exception_count;
        bool m_active{ true };

    public:
        explicit TransactionGuard(SQLiteWrapper & db) :
            m_db{ db }, m_exception_count{ std::uncaught_exceptions() }
        {
            m_db.Execute("BEGIN TRANSACTION;");
        }

        void Commit()
        {
            m_db.Execute("COMMIT;");
            m_active = false;
        }

        ~TransactionGuard() noexcept
        {
            if (!m_active) return;
            try
            {
                if (std::uncaught_exceptions() > m_exception_count)
                {
                    m_db.Execute("ROLLBACK;");
                }
                else
                {
                    m_db.Execute("COMMIT;");
                }
            }
            catch (const std::exception & e)
            {
                Logger::Log(LogLevel::Error,
                            "TransactionGuard: Failed to commit or rollback transaction: "
                            + std::string(e.what()));
            }
        }

        TransactionGuard(const TransactionGuard &) = delete;
        TransactionGuard & operator=(const TransactionGuard &) = delete;
    };

    explicit SQLiteWrapper(const std::filesystem::path & database_path, bool read_only = false) :
        m_database_ptr{ nullptr }, m_statement_ptr{ nullptr }
    {
        const auto path_u8 = database_path.u8string();

        const std::string path_utf8{
            reinterpret_cast<const char*>(path_u8.data()),
            path_u8.size()
        };
        const auto return_code{ [&]
        {
#ifdef _WIN32
            if (!read_only)
                return sqlite3_open16(database_path.wstring().c_str(), &m_database_ptr);
#endif
            return sqlite3_open_v2(path_utf8.c_str(), &m_database_ptr,
                read_only ? SQLITE_OPEN_READONLY : SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE, nullptr);
        }() };
        if (return_code != SQLITE_OK)
        {
            const auto reason = ErrorMessage();
            sqlite3_close(m_database_ptr);
            m_database_ptr = nullptr;
            throw std::runtime_error("Cannot open database: " + reason);
        }
        Execute("PRAGMA foreign_keys = ON;");
    }

    ~SQLiteWrapper()
    {
        if (m_statement_ptr)
        {
            Finalize();
        }
        if (m_database_ptr)
        {
            int rc{ sqlite3_close(m_database_ptr) };
            if (rc == SQLITE_BUSY)
            {
                Finalize();
                rc = sqlite3_close(m_database_ptr);
            }
            if (rc != SQLITE_OK)
            {
                Logger::Log(LogLevel::Error,
                            "SQLiteWrapper: Failed to close database: "
                            + std::string(sqlite3_errstr(rc)));
            }
            m_database_ptr = nullptr;
        }
    }

    SQLiteWrapper(const SQLiteWrapper &) = delete;
    SQLiteWrapper & operator=(const SQLiteWrapper &) = delete;

    int ColumnCount() const { return sqlite3_column_count(m_statement_ptr); }
    int ColumnType(int index) const { return sqlite3_column_type(m_statement_ptr,index); }
    bool IsNull(int index) const { return ColumnType(index)==SQLITE_NULL; }
    std::filesystem::path Filename() const { return sqlite3_db_filename(m_database_ptr,"main"); }

    static int StepDone() { return SQLITE_DONE; }
    static int StepRow() { return SQLITE_ROW; }
    std::string ErrorMessage() const { return std::string(sqlite3_errmsg(m_database_ptr)); }

    void Reset()
    {
        if (m_statement_ptr == nullptr)
        {
            throw std::runtime_error("Reset called but statement pointer is null!");
        }
        sqlite3_reset(m_statement_ptr);
        sqlite3_clear_bindings(m_statement_ptr);
    }

    int StepNext()
    {
        if (m_statement_ptr == nullptr)
        {
            throw std::runtime_error("StepNext called but statement pointer is null!");
        }
        return sqlite3_step(m_statement_ptr);
    }

    void Execute(const std::string & sql)
    {
        char * error_message{ nullptr };
        auto return_code{ sqlite3_exec(m_database_ptr, sql.c_str(), nullptr, nullptr, &error_message) };
        if (return_code != SQLITE_OK)
        {
            std::string msg{ (error_message ? error_message : "Unknown error") };
            sqlite3_free(error_message);
            throw std::runtime_error("Execute SQL failed: " + msg);
        }
    }

    void Prepare(const std::string & sql)
    {
        Finalize();
        auto return_code{ sqlite3_prepare_v2(m_database_ptr, sql.c_str(), -1, &m_statement_ptr, nullptr) };
        if (return_code != SQLITE_OK)
        {
            throw std::runtime_error("Prepared failed: " + ErrorMessage());
        }
    }

    void StepOnce()
    {
        if (m_statement_ptr == nullptr)
        {
            throw std::runtime_error("StepOnce called but statement pointer is null!");
        }
        auto return_code{ sqlite3_step(m_statement_ptr) };
        if (return_code != SQLITE_DONE)
        {
            Finalize();
            throw std::runtime_error("Statement step failed: " + ErrorMessage());
        }
    }
    
    void Finalize()
    {
        if (m_statement_ptr)
        {
            sqlite3_finalize(m_statement_ptr);
        }
        m_statement_ptr = nullptr;
    }

    template<typename T>
    void Bind(int index, const T & value)
    {
        if (!m_statement_ptr)
        {
            throw std::runtime_error("Statement pointer is null!");
        }
        auto return_code{ SQLiteBinder<T>::Bind(m_statement_ptr, index, value) };
        if (return_code != SQLITE_OK)
        {
            Finalize();
            throw std::runtime_error("Bind failed: " + ErrorMessage());
        }
    }

    template<typename T>
    T GetColumn(int index)
    {
        if (!m_statement_ptr)
        {
            throw std::runtime_error("Statement pointer is null!");
        }
        return SQLiteColumnReader<T>::Get(m_statement_ptr, index);
    }

};

} // namespace rhbm_gem
