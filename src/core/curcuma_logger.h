/*
 * <Curcuma Logging System>
 * Copyright (C) 2025 Claude AI - Generated Code
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#pragma once

#include "json.hpp"
#include <chrono>
#include <fmt/color.h>
#include <fmt/core.h>
#include <set>
#include <functional>
#include <cstdint>
#include <sstream>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <vector>

using json = nlohmann::json;

class CurcumaLogger {
public:
    enum class OutputFormat {
        TERMINAL, // With colors and prefixes [PARAM], [OK], etc.
        PLAIN,    // No colors, no prefixes - content only (like ORCA/Gaussian)
        RAW,      // Data only (for scripting)
        MARKDOWN  // For documentation
    };

private:
    static int m_verbosity;
    static bool m_use_colors;
    static OutputFormat m_format;
    static std::chrono::high_resolution_clock::time_point m_start_time;
    static bool m_progress_enabled; // Claude Generated: global on/off for live progress bars

public:
    // Configuration methods
    // ------------------------------------------------------------------
    // Capturing the output  -  Claude Generated 2026
    //
    // curcuma prints. Embedded in a GUI that is a problem: the text goes to a
    // terminal nobody is looking at, which is why qurcuma runs every controller at
    // verbosity 0 and had to have SimpleMD::stopReason() retrofitted just to learn
    // why a run ended.
    //
    // A sink is THREAD-LOCAL on purpose. Two CurcumaMethods can run at once -- the
    // MD worker and a job started from a chat window -- and a process-wide sink
    // would hand each of them the other's output.
    // ------------------------------------------------------------------
    enum class SinkLevel { Debug = 0,
        Info = 1,
        Warning = 2,
        Error = 3 };

    using Sink = std::function<void(SinkLevel, const std::string&)>;

    /// Captures everything the CURRENT THREAD logs while it is alive. Scopes nest;
    /// every scope on the stack sees the message, so an outer "capture this whole
    /// job" still works when an inner one is installed.
    class SinkScope {
    public:
        explicit SinkScope(Sink sink);
        ~SinkScope();
        SinkScope(const SinkScope&) = delete;
        SinkScope& operator=(const SinkScope&) = delete;

        /// Identifies this capture, so records can be attributed to a run.
        std::uint64_t id() const { return m_id; }

    private:
        std::uint64_t m_id = 0;
    };

    /// How many sinks are active on this thread. For tests and diagnostics.
    static std::size_t active_sink_count();

    /// Process-wide default, as before. The CLI sets this once.
    // Claude Generated (Oct 16, 2026): also updates this thread's override when one is active (defined in
    // curcuma_logger.cpp). set_verbosity() used to change the global level only; since the per-thread override
    // (d2cbb701, Sep 9) every set_verbosity() call made inside a CurcumaMethod scope on that thread was
    // ineffective, because get_verbosity() reads the override first. About 80 call sites (silence a
    // section, re-assert the level after setup, restore) assume the call takes effect on the calling thread;
    // seven cli_confscan tests and cli_gfnff_06/07 failed on it. Threads without an override are unchanged.
    static void set_verbosity(int level);

    // Claude Generated 2026 - Per-thread override.
    //
    // CurcumaMethod used to save and restore the *global* level around its own
    // lifetime, with a comment stating the assumption: single-threaded, strictly
    // nested. qurcuma breaks both -- the MD worker and a job from the chat dock
    // overlap -- and then one destructor restores a level another thread had
    // captured, leaving a run either mute or shouting.
    //
    // -1 means "no override, use the process default", which is also what restores
    // the previous state when a scope ends.
    static void set_thread_verbosity(int level);
    static int thread_verbosity();
    /// Claude Generated (Oct 2026): per-thread floor for warn() only, -1 = none (the default). A caller
    /// that runs a helper one level below itself (SimpleMD's energy calculator) keeps the helper's warnings
    /// at its own level; info()/result() still follow the lowered level. Set and restored by
    /// EnergyCalculator::CalculateEnergy() when setWarnVerbosity() was called (Known Issue #44).
    static void set_thread_warn_floor(int level);
    static int thread_warn_floor();
    /// The level actually in force on this thread.
    static int effective_verbosity();
    static void set_colors(bool enable) { m_use_colors = enable; }
    static void set_format(OutputFormat fmt) { m_format = fmt; }
    static int get_verbosity() { return effective_verbosity(); }
    static bool colors_enabled() { return m_use_colors; }

    // Claude Generated: global progress-bar switch. Disabled via -noprogress or when
    // stdout is not a TTY (so redirected output / tests stay free of carriage-return noise).
    static void set_progress_enabled(bool enable) { m_progress_enabled = enable; }
    static bool progress_enabled() { return m_progress_enabled; }

    // Plain mode convenience methods - Claude Generated
    static void set_plain_mode(bool enable)
    {
        if (enable) {
            m_format = OutputFormat::PLAIN;
            m_use_colors = false;
        } else {
            m_format = OutputFormat::TERMINAL;
            // Colors remain as configured
        }
    }
    static bool plain_mode() { return m_format == OutputFormat::PLAIN; }

    // Initialize logger with environment detection
    static void initialize(int verbosity = 2, bool auto_detect_colors = true);

    // Core logging functions with verbosity control
    static void error(const std::string& msg);
    static void warn(const std::string& msg);
    static void success(const std::string& msg);
    static void result(const std::string& msg);  // Claude Generated: Neutral result reporting at level 1+
    static void info(const std::string& msg);
    static void citation(const std::string& key);

    // Parameter logging with different types
    static void param(const std::string& key, const std::string& value);
    static void param(const std::string& key, int value);
    static void param(const std::string& key, double value);
    static void param(const std::string& key, bool value);

    // JSON parameter table printing
    static void param_table(const json& parameters, const std::string& title = "Parameters");
    static void param_comparison_table(const json& defaults, const json& controller, const std::string& title = "Parameter Settings");

    // Special formatting functions
    static void result_raw(const std::string& data);

    /// Claude Generated 2026 - Drop-in for `std::cout << a << b << std::endl`.
    ///
    /// Same stream semantics, so the formatting of numbers is byte-for-byte what
    /// std::cout produced; unconditional, so migrating a print does not silently
    /// hide it at low verbosity; and it reaches any sink, which is the point --
    /// curcuma's setup chatter went to a terminal nobody was watching.
    template <typename... Args>
    static void raw(Args&&... args)
    {
        std::ostringstream stream;
        (stream << ... << args);
        result_raw(stream.str());
    }
    static void progress(int current, int total, const std::string& msg);
    // Claude Generated: live in-place progress bar (carriage-return). No-op when the global
    // switch is off (set_progress_enabled). The caller handles verbosity gating, because the
    // logger's verbosity is lowered by sub-objects mid-task. Call progress_done() once to close
    // the line with '\n'.
    static void progress_bar(int current, int total, const std::string& label);
    static void progress_done();
    static void header(const std::string& title);

    /* Claude Generated (Jul 2026): section banner that is visible at verbosity >= 1.
     * header() is gated at verbosity >= 2, so at the default level a long-running driver
     * (ConfSearch) printed one undifferentiated stream of [RESULT] lines with no visible
     * block structure. section() emits a blank line plus a framed title:
     *   major=false -> "--- <title> ---"
     *   major=true  -> a full-width '=' rule above and below the title
     * ASCII only (project rule: no box-drawing characters). */
    static void section(const std::string& title, bool major = false);

    /* Blank separator line at verbosity >= 1 (no prefix, no color). */
    static void blank_line();

    // Unit-aware output functions
    static void energy_rel(double value_eh, const std::string& label);
    static void energy_abs(double value_eh, const std::string& label);
    static void length(double value_bohr, const std::string& label);
    static void time(double value_aut, const std::string& label);

// Debug functions (only available in debug builds)
#ifdef CURCUMA_DEBUG
    static void debug(int level, const std::string& msg);
    static void debug_var(const std::string& name, const std::string& value);
    static void debug_timing(const std::string& label);
#endif

    // Modern template-based logging functions - Claude Generated
    template <typename... Args>
    static void error_fmt(fmt::format_string<Args...> format_str, Args&&... args)
    {
        std::string msg = fmt::format(format_str, std::forward<Args>(args)...);
        error(msg);
    }

    template <typename... Args>
    static void warn_fmt(fmt::format_string<Args...> format_str, Args&&... args)
    {
        std::string msg = fmt::format(format_str, std::forward<Args>(args)...);
        warn(msg);
    }

    template <typename... Args>
    static void success_fmt(fmt::format_string<Args...> format_str, Args&&... args)
    {
        std::string msg = fmt::format(format_str, std::forward<Args>(args)...);
        success(msg);
    }

    template <typename... Args>
    static void result_fmt(fmt::format_string<Args...> format_str, Args&&... args)  // Claude Generated
    {
        std::string msg = fmt::format(format_str, std::forward<Args>(args)...);
        result(msg);
    }

    template <typename... Args>
    static void info_fmt(fmt::format_string<Args...> format_str, Args&&... args)
    {
        std::string msg = fmt::format(format_str, std::forward<Args>(args)...);
        info(msg);
    }

    template <typename... Args>
    static void citation_fmt(fmt::format_string<Args...> format_str, Args&&... args)
    {
        // Deprecated: use CitationRegistry::cite(key) directly
        std::string msg = fmt::format(format_str, std::forward<Args>(args)...);
        citation(msg);
    }

    // Template-based param function for any type
    template <typename T>
    static void param_value(const std::string& key, const T& value)
    {
        if constexpr (std::is_same_v<T, std::string>) {
            param(key, value);
        } else if constexpr (std::is_integral_v<T>) {
            param(key, static_cast<int>(value));
        } else if constexpr (std::is_floating_point_v<T>) {
            param(key, static_cast<double>(value));
        } else if constexpr (std::is_same_v<T, bool>) {
            param(key, value);
        } else {
            // Fallback for other types using fmt formatting
            std::string value_str = fmt::format("{}", value);
            param(key, value_str);
        }
    }

private:
    // Claude Generated (April 2026): Citation registry — short keys → full references
    // Methods register a key at init, full citation is printed at program end.
    static std::unordered_map<std::string, std::string> m_citation_registry;
    static std::set<std::string> m_used_citations;

public:
    // Register a citation key. Multiple calls with the same key are deduplicated.
    // If the key is not in the registry, the full text is stored directly.
    // If the key matches a known registry entry, the registry text is used.
    static void addCitation(const std::string& key, const std::string& full_text = "");

    // Print all collected citations (call at program end). Always prints regardless of verbosity.
    static void printCitations();

    // Claude Generated (April 2026): Citation key registry
    // Maps short keys (e.g. "gfnff") to full citation strings.
    // Methods call addCitation("gfnff") at init, printCitations() at program end.
    static void initCitationRegistry();

private:
    // Helper functions for internal formatting
    static void log_colored(fmt::color color, const std::string& prefix, const std::string& msg,
        bool force_visible = false, SinkLevel level = SinkLevel::Info);
    static void log_plain(const std::string& msg);
    /// Hand @p text to every sink on this thread. Never throws into the caller.
    static void emit_to_sinks(SinkLevel level, const std::string& text);
    static std::string format_json_value(const json& value);
    static std::string format_energy_relative(double eh_diff);
    static std::string format_time(double fs);
    static std::string get_elapsed_time();
};