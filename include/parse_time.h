/**
 * @file parse_time.h
 * @brief Parse user-friendly time strings (e.g. 1h, 2d).
 */
#ifndef PARSE_TIME_H
#define PARSE_TIME_H

#include <string>
#include <stdexcept>

inline double parseTime(const std::string& timeStr) {
    if (timeStr.size() < 2) {
        throw std::invalid_argument("time value too short: " + timeStr);
    }

    const char unit = timeStr.back();
    const std::string value_part = timeStr.substr(0, timeStr.size() - 1);

    double timeValue = 0.0;
    try {
        timeValue = std::stod(value_part);
    } catch (const std::exception&) {
        throw std::invalid_argument("invalid numeric value in time string: " + timeStr);
    }

    constexpr double HOURS_TO_DAYS = 1.0 / 24.0;
    constexpr double DAYS_PER_MONTH = 30.4167;
    constexpr double DAYS_PER_YEAR = 365.25;

    switch (unit) {
        case 'h':
            return timeValue * HOURS_TO_DAYS;
        case 'd':
            return timeValue;
        case 'm':
            return timeValue * DAYS_PER_MONTH;
        case 'y':
            return timeValue * DAYS_PER_YEAR;
        default:
            throw std::invalid_argument("unknown time unit: " + timeStr);
    }
}

#endif
