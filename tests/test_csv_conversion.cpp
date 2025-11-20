// tests/test_csv_conversion.cpp
#include <gtest/gtest.h>
#include <fstream>
#include <filesystem>
#include <string>
#include "kepler_to_cartesian.h"

class CSVConversionTest : public ::testing::Test {
protected:
    void SetUp() override {
        test_dir = "test_csv_data";
        std::filesystem::create_directory(test_dir);
    }

    void TearDown() override {
        std::filesystem::remove_all(test_dir);
    }

    std::string test_dir;
};

TEST_F(CSVConversionTest, ConvertOrbitalElementsToCSV_Basic) {
    // Create a simple orbital elements CSV
    const std::string input_file = test_dir + "/test_orbital.csv";
    const std::string output_file = test_dir + "/test_cartesian.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,H,albedo\n";
        file << "0.0,1.0,0.0,0.0,0.0,0.0,2451544.5,TestBody,AST,100.0,10.0,0.5\n";
    }

    // Convert without MBA filter
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);

    // Verify output file exists and has correct format
    ASSERT_TRUE(std::filesystem::exists(output_file));
    
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line);
    
    // Should contain: id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z
    EXPECT_FALSE(line.empty());
    EXPECT_NE(line.find("TestBody"), std::string::npos);
    EXPECT_NE(line.find("AST"), std::string::npos);
}

TEST_F(CSVConversionTest, ConvertOrbitalElementsToCSV_WithGM) {
    // Test GM mass calculation priority
    const std::string input_file = test_dir + "/test_gm.csv";
    const std::string output_file = test_dir + "/test_gm_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,H,albedo,GM\n";
        // GM = 62.6284 km³/s² (Ceres)
        // Expected mass = 62.6284 / 6.67430e-20 = 9.39e+20 kg
        file << "0.0796,2.766,10.59,80.25,73.30,231.54,2461000.5,Ceres,MBA,939.4,3.35,0.090,62.6284\n";
    }

    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);

    // Read output and check mass
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line);
    
    // Parse mass (4th field)
    size_t pos = 0;
    for (int i = 0; i < 3; i++) {
        pos = line.find(',', pos) + 1;
    }
    size_t next_pos = line.find(',', pos);
    std::string mass_str = line.substr(pos, next_pos - pos);
    double mass = std::stod(mass_str);
    
    // Mass should be close to expected value from GM
    EXPECT_NEAR(mass, 9.39e20, 1e18); // Allow some tolerance
}

TEST_F(CSVConversionTest, MBAFilter_Enabled) {
    // Test MBA filtering (diameter < 10km should be filtered)
    const std::string input_file = test_dir + "/test_mba_filter.csv";
    const std::string output_file = test_dir + "/test_mba_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,H,albedo\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,MBA_Large,MBA,15.0,10.0,0.15\n"; // >= 10km, should pass
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,MBA_Small,MBA,5.0,12.0,0.15\n";   // < 10km, should be filtered
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,Other,OMB,8.0,11.0,0.15\n";      // Not MBA, should pass
    }

    // Convert with MBA filter enabled
    bool result = convertOrbitalElementsToCSV(input_file, output_file, true);
    EXPECT_TRUE(result);

    // Count bodies in output
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    
    int count = 0;
    bool found_large = false;
    bool found_small = false;
    bool found_other = false;
    
    while (std::getline(out, line)) {
        if (!line.empty()) {
            count++;
            if (line.find("MBA_Large") != std::string::npos) found_large = true;
            if (line.find("MBA_Small") != std::string::npos) found_small = true;
            if (line.find("Other") != std::string::npos) found_other = true;
        }
    }
    
    // Should have 2 bodies: MBA_Large and Other (MBA_Small filtered)
    EXPECT_EQ(count, 2);
    EXPECT_TRUE(found_large);
    EXPECT_FALSE(found_small); // Should be filtered
    EXPECT_TRUE(found_other);
}

TEST_F(CSVConversionTest, MBAFilter_Disabled) {
    // Test that MBA filter can be disabled
    const std::string input_file = test_dir + "/test_mba_nofilter.csv";
    const std::string output_file = test_dir + "/test_mba_nofilter_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,H,albedo\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,MBA_Small,MBA,5.0,12.0,0.15\n"; // < 10km
    }

    // Convert without MBA filter
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);

    // Should include the small MBA when filter is disabled
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line);
    
    EXPECT_NE(line.find("MBA_Small"), std::string::npos);
}

TEST_F(CSVConversionTest, CombineCSVFiles_Duplicates) {
    // Test duplicate removal in combineCSVFiles
    const std::string file1 = test_dir + "/file1.csv";
    const std::string file2 = test_dir + "/file2.csv";
    const std::string output = test_dir + "/combined.csv";
    
    // Create two files with duplicate positions (different names)
    {
        std::ofstream f1(file1);
        f1 << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        f1 << "0,BodyOriginal,DWA,1.3e22,10.0,20.0,5.0,0.1,0.2,0.3\n";
    }
    
    {
        std::ofstream f2(file2);
        f2 << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        f2 << "0,BodyDuplicate,DWA,1.3e22,10.0,20.0,5.0,0.11,0.21,0.31\n"; // Duplicate position
        f2 << "1,NewBody,AST,1.0e18,1.0,2.0,3.0,0.01,0.02,0.03\n";
    }

    combineCSVFiles(file1, file2, output);

    // Count bodies (should be 3: Sun + BodyOriginal + NewBody, duplicate position removed)
    std::ifstream out(output);
    std::string line;
    std::getline(out, line); // Skip header
    
    int count = 0;
    int original_count = 0;
    int duplicate_count = 0;
    
    while (std::getline(out, line)) {
        if (!line.empty()) {
            count++;
            if (line.find("BodyOriginal") != std::string::npos) original_count++;
            if (line.find("BodyDuplicate") != std::string::npos) duplicate_count++;
        }
    }
    
    EXPECT_EQ(count, 3); // Sun + BodyOriginal + NewBody
    EXPECT_EQ(original_count, 1);
    EXPECT_EQ(duplicate_count, 0); // duplicate position removed
}

TEST_F(CSVConversionTest, CombineCSVFiles_AllowsSameNameDifferentPosition) {
    const std::string file1 = test_dir + "/name_dup_file1.csv";
    const std::string file2 = test_dir + "/name_dup_file2.csv";
    const std::string output = test_dir + "/name_dup_combined.csv";

    {
        std::ofstream f1(file1);
        f1 << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        f1 << "0,Pluto,DWA,1.3e22,10.0,20.0,5.0,0.1,0.2,0.3\n";
    }

    {
        std::ofstream f2(file2);
        f2 << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        f2 << "0,Pluto,DWA,1.3e22,15.0,25.0,8.0,0.11,0.21,0.31\n"; // Same name, different position
    }

    combineCSVFiles(file1, file2, output);

    std::ifstream out(output);
    std::string line;
    std::getline(out, line); // header

    int count = 0;
    int pluto_count = 0;

    while (std::getline(out, line)) {
        if (!line.empty()) {
            count++;
            if (line.find("Pluto") != std::string::npos) {
                pluto_count++;
            }
        }
    }

    EXPECT_EQ(count, 3); // Sun + 2 Plutos
    EXPECT_EQ(pluto_count, 2); // both retained
}

TEST_F(CSVConversionTest, CombineCSVFiles_SunAdded) {
    // Test that Sun is added at origin
    const std::string file1 = test_dir + "/planets.csv";
    const std::string file2 = test_dir + "/asteroids.csv";
    const std::string output = test_dir + "/combined_sun.csv";
    
    {
        std::ofstream f1(file1);
        f1 << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        f1 << "0,Mercury,PLA,3.3e23,0.4,0.0,0.0,0.0,1.0,0.0\n";
    }
    
    {
        std::ofstream f2(file2);
        f2 << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        f2 << "0,Asteroid1,AST,1.0e15,2.0,3.0,1.0,0.1,0.2,0.3\n";
    }

    combineCSVFiles(file1, file2, output);

    // Check that Sun is first with correct properties
    std::ifstream out(output);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line); // First body should be Sun
    
    EXPECT_NE(line.find("Sun"), std::string::npos);
    EXPECT_NE(line.find("STA"), std::string::npos);
    EXPECT_NE(line.find("1.98847e+30"), std::string::npos); // Sun mass
    EXPECT_NE(line.find("0,0,0"), std::string::npos); // Position at origin
}

// ==================== Additional Coverage Tests ====================

TEST_F(CSVConversionTest, AlbedoApproximation_AMO) {
    // Test albedo approximation for AMO class
    const std::string input_file = test_dir + "/test_albedo_amo.csv";
    const std::string output_file = test_dir + "/test_albedo_amo_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.5,1.5,10.0,0.0,0.0,0.0,2451544.5,AMO_Body,AMO,50.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_MBA) {
    // Test albedo approximation for MBA class
    const std::string input_file = test_dir + "/test_albedo_mba.csv";
    const std::string output_file = test_dir + "/test_albedo_mba_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,MBA_Body,MBA,100.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, DiameterFromH) {
    // Test diameter calculation from H-magnitude
    const std::string input_file = test_dir + "/test_diameter_h.csv";
    const std::string output_file = test_dir + "/test_diameter_h_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,H,albedo\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,H_Body,AST,10.0,0.15\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, MassFromDiameter) {
    // Test mass calculation from diameter (no direct mass or GM)
    const std::string input_file = test_dir + "/test_mass_diameter.csv";
    const std::string output_file = test_dir + "/test_mass_diameter_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,albedo\n";
        // Low albedo (< 0.1) -> C-type -> rho = 1380 kg/m³
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,C_Body,AST,100.0,0.05\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
    
    // Verify mass was calculated (should be non-zero)
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line);
    
    // Parse mass (4th field: id,name,class,mass,...)
    size_t pos = 0;
    for (int i = 0; i < 3; i++) {
        pos = line.find(',', pos) + 1;
    }
    size_t next_pos = line.find(',', pos);
    std::string mass_str = line.substr(pos, next_pos - pos);
    double mass = std::stod(mass_str);
    
    EXPECT_GT(mass, 0.0); // Mass should be calculated
}

TEST_F(CSVConversionTest, ExcludeClasses) {
    // Test excluding specific orbit classes
    const std::string input_file = test_dir + "/test_exclude.csv";
    const std::string output_file = test_dir + "/test_exclude_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,TNO_Body,TNO,500.0\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,AST_Body,AST,50.0\n";
    }
    
    std::vector<std::string> exclude = {"TNO", "CEN"};
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false, 0, exclude);
    EXPECT_TRUE(result);
    
    // Verify TNO was excluded but AST was included
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    
    bool found_tno = false;
    bool found_ast = false;
    while (std::getline(out, line)) {
        if (line.find("TNO_Body") != std::string::npos) found_tno = true;
        if (line.find("AST_Body") != std::string::npos) found_ast = true;
    }
    
    EXPECT_FALSE(found_tno); // Should be excluded
    EXPECT_TRUE(found_ast);  // Should be included
}

TEST_F(CSVConversionTest, MaxBodiesLimit) {
    // Test max bodies limit
    const std::string input_file = test_dir + "/test_max_bodies.csv";
    const std::string output_file = test_dir + "/test_max_bodies_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        for (int i = 0; i < 10; ++i) {
            file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,Body" << i << ",AST,50.0\n";
        }
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false, 5);
    EXPECT_TRUE(result);
    
    // Count bodies in output
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    
    int count = 0;
    while (std::getline(out, line)) {
        if (!line.empty()) count++;
    }
    
    EXPECT_EQ(count, 5); // Should be limited to 5
}

TEST_F(CSVConversionTest, UnknownAlbedoClass) {
    // Test unknown albedo class handling
    const std::string input_file = test_dir + "/test_unknown_class.csv";
    const std::string output_file = test_dir + "/test_unknown_class_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,UnknownBody,XXX,50.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_IMB) {
    // Test IMB class albedo approximation
    const std::string input_file = test_dir + "/test_albedo_imb.csv";
    const std::string output_file = test_dir + "/test_albedo_imb_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,1.5,5.0,0.0,0.0,0.0,2451544.5,IMB_Body,IMB,30.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_OMB) {
    // Test OMB class albedo approximation
    const std::string input_file = test_dir + "/test_albedo_omb.csv";
    const std::string output_file = test_dir + "/test_albedo_omb_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,OMB_Body,OMB,100.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_CEN) {
    // Test CEN class albedo approximation
    const std::string input_file = test_dir + "/test_albedo_cen.csv";
    const std::string output_file = test_dir + "/test_albedo_cen_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,CEN_Body,CEN,200.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_TJN) {
    // Test TJN class albedo approximation
    const std::string input_file = test_dir + "/test_albedo_tjn.csv";
    const std::string output_file = test_dir + "/test_albedo_tjn_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,5.2,5.0,0.0,0.0,0.0,2451544.5,TJN_Body,TJN,150.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_TNO) {
    // Test TNO class albedo approximation
    const std::string input_file = test_dir + "/test_albedo_tno.csv";
    const std::string output_file = test_dir + "/test_albedo_tno_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,30.0,5.0,0.0,0.0,0.0,2451544.5,TNO_Body,TNO,500.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, MBAFilter_ZeroDiameter) {
    // Test MBA filtering with zero diameter (should be skipped)
    const std::string input_file = test_dir + "/test_mba_zero_diameter.csv";
    const std::string output_file = test_dir + "/test_mba_zero_diameter_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,MBA_Zero,MBA,0.0\n"; // Zero diameter
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,MBA_Valid,MBA,15.0\n"; // Valid diameter
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, true);
    EXPECT_TRUE(result);
    
    // Count bodies in output
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    
    int count = 0;
    bool found_zero = false;
    bool found_valid = false;
    
    while (std::getline(out, line)) {
        if (!line.empty()) {
            count++;
            if (line.find("MBA_Zero") != std::string::npos) found_zero = true;
            if (line.find("MBA_Valid") != std::string::npos) found_valid = true;
        }
    }
    
    EXPECT_FALSE(found_zero); // Should be filtered (zero diameter)
    EXPECT_TRUE(found_valid);  // Should be included
}

TEST_F(CSVConversionTest, AlbedoApproximation_STA) {
    // Test STA class (should use default albedo range)
    const std::string input_file = test_dir + "/test_albedo_sta.csv";
    const std::string output_file = test_dir + "/test_albedo_sta_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.0,1.0,0.0,0.0,0.0,0.0,2451544.5,Sun,STA,1392000.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, AlbedoApproximation_PLA) {
    // Test PLA class (should use default albedo range)
    const std::string input_file = test_dir + "/test_albedo_pla.csv";
    const std::string output_file = test_dir + "/test_albedo_pla_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter\n";
        file << "0.05,1.0,0.0,0.0,0.0,0.0,2451544.5,Earth,PLA,12756.0\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    ASSERT_TRUE(std::filesystem::exists(output_file));
}

TEST_F(CSVConversionTest, MassCalculation_Stype) {
    // Test mass calculation for S-type (albedo 0.1-0.2)
    const std::string input_file = test_dir + "/test_mass_stype.csv";
    const std::string output_file = test_dir + "/test_mass_stype_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,albedo\n";
        // S-type: albedo 0.15 -> rho = 2710 kg/m³
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,S_Body,AST,100.0,0.15\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    
    // Verify mass was calculated
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line);
    
    size_t pos = 0;
    for (int i = 0; i < 3; i++) {
        pos = line.find(',', pos) + 1;
    }
    size_t next_pos = line.find(',', pos);
    std::string mass_str = line.substr(pos, next_pos - pos);
    double mass = std::stod(mass_str);
    
    EXPECT_GT(mass, 0.0); // Mass should be calculated
}

TEST_F(CSVConversionTest, MassCalculation_Mtype) {
    // Test mass calculation for M-type (albedo > 0.2)
    const std::string input_file = test_dir + "/test_mass_mtype.csv";
    const std::string output_file = test_dir + "/test_mass_mtype_out.csv";
    
    {
        std::ofstream file(input_file);
        file << "e,a,i,om,w,ma,epoch,name,class,diameter,albedo\n";
        // M-type: albedo 0.25 -> rho = 5320 kg/m³
        file << "0.1,2.5,5.0,0.0,0.0,0.0,2451544.5,M_Body,AST,100.0,0.25\n";
    }
    
    bool result = convertOrbitalElementsToCSV(input_file, output_file, false);
    EXPECT_TRUE(result);
    
    // Verify mass was calculated
    std::ifstream out(output_file);
    std::string line;
    std::getline(out, line); // Skip header
    std::getline(out, line);
    
    size_t pos = 0;
    for (int i = 0; i < 3; i++) {
        pos = line.find(',', pos) + 1;
    }
    size_t next_pos = line.find(',', pos);
    std::string mass_str = line.substr(pos, next_pos - pos);
    double mass = std::stod(mass_str);
    
    EXPECT_GT(mass, 0.0); // Mass should be calculated
}

