#include <gtest/gtest.h>
#include <fstream>
#include <filesystem>
#include <iterator>
#include <vector>
#include <string>

#include "body.h"
#include "io.h"

class IOTest : public ::testing::Test {
protected:
    void SetUp() override {
        test_dir = "test_data";
        std::filesystem::create_directory(test_dir);
    }

    void TearDown() override {
        std::filesystem::remove_all(test_dir);
    }

    std::string test_dir;
};

TEST_F(IOTest, ReadCSV_ValidFile) {
    const std::string csv_file = test_dir + "/test.csv";
    {
        std::ofstream file(csv_file);
        file << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        file << "1,Body1,ClassA,5.0,1.0,2.0,3.0,0.1,0.2,0.3\n";
        file << "2,Body2,ClassB,10.0,4.0,5.0,6.0,0.4,0.5,0.6\n";
    }

    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;

    // Read all bodies without limit
    ASSERT_TRUE(readCSV(csv_file, masses, positions, velocities, names, orbit_classes, 0));

    EXPECT_EQ(masses.size(), 2u);
    EXPECT_DOUBLE_EQ(masses[0], 5.0);
    EXPECT_DOUBLE_EQ(masses[1], 10.0);

    ASSERT_EQ(positions.size(), 2u);
    EXPECT_DOUBLE_EQ(positions[0].x, 1.0);
    EXPECT_DOUBLE_EQ(positions[1].y, 5.0);

    ASSERT_EQ(velocities.size(), 2u);
    EXPECT_DOUBLE_EQ(velocities[0].vx, 0.1);
    EXPECT_DOUBLE_EQ(velocities[1].vz, 0.6);

    EXPECT_EQ(names[0], "Body1");
    EXPECT_EQ(names[1], "Body2");

    EXPECT_EQ(orbit_classes.size(), 2u);
    EXPECT_NE(orbit_classes[0], orbit_classes[1]);
}

TEST_F(IOTest, SaveState_ValidFile) {
    const std::string output_dir = test_dir;
    const int counter = 1;

    std::vector<double> masses = {5.0, 10.0};
    std::vector<Position> positions = {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}};

    saveState(output_dir, counter, masses, positions, velocities);

    const std::string saved_file = output_dir + "/output_00001.csv";
    ASSERT_TRUE(std::filesystem::exists(saved_file));

    std::ifstream file(saved_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();

    EXPECT_NE(content.find("id,mass,x,y,z,vx,vy,vz"), std::string::npos);
    EXPECT_NE(content.find("0,5,1,2,3,0.1,0.2,0.3"), std::string::npos);
    EXPECT_NE(content.find("1,10,4,5,6,0.4,0.5,0.6"), std::string::npos);
}

TEST_F(IOTest, WriteVTPFile_ValidFile) {
    const int rank = 0;
    const int counter = 1;
    std::vector<double> masses = {5.0, 10.0};
    std::vector<Position> positions = {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}};
    std::vector<Acceleration> accelerations = {{0.01, 0.02, 0.03}, {0.04, 0.05, 0.06}};
    std::vector<std::string> names = {"Body1", "Body2"};
    std::vector<int> orbit_classes = {0, 1};
    std::vector<int> ids = {0, 1};

    const std::string output_dir = test_dir;

    writeVTPFile(rank, counter, masses, positions, velocities,
                 accelerations, names, orbit_classes,
                 ids, 5.0, -10.0, -5.0, 2.0,
                 output_dir);

    const std::string vtp_file = output_dir + "/0/sim.1.vtp";
    ASSERT_TRUE(std::filesystem::exists(vtp_file));
}

TEST_F(IOTest, UpdatePVDFile_ValidFile) {
    // Prepare a template PVD file in the test directory
    const std::string pvd_file = test_dir + "/simulation.pvd";
    const double current_time = 0.0;
    {
        std::ofstream file(pvd_file);
        file << "<?xml version=\"1.0\"?>\n";
        file << "<VTKFile type=\"Collection\">\n";
        file << "<Collection>\n";
        file << "</Collection>\n";
        file << "</VTKFile>\n";
    }

    // Invoke the update, writing back into the same directory
    updatePVDFile(pvd_file, 1, 0, current_time, test_dir);

    const std::string saved_file = test_dir + "/simulation.pvd";
    ASSERT_TRUE(std::filesystem::exists(saved_file));

    std::ifstream file(saved_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();

    EXPECT_NE(content.find("VTKFile"), std::string::npos);
    EXPECT_NE(content.find("Collection"), std::string::npos);
}

TEST_F(IOTest, UpdatePVDFile_MultipleRanks) {
    // Test PVD file update with multiple ranks
    const std::string pvd_file = test_dir + "/multi_rank.pvd";
    {
        std::ofstream file(pvd_file);
        file << "<?xml version=\"1.0\"?>\n";
        file << "<VTKFile type=\"Collection\">\n";
        file << "<Collection>\n";
        file << "</Collection>\n";
        file << "</VTKFile>\n";
    }

    // Test with 4 ranks
    updatePVDFile(pvd_file, 4, 1, 1.0, test_dir);

    ASSERT_TRUE(std::filesystem::exists(pvd_file));
    
    std::ifstream file(pvd_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();

    EXPECT_NE(content.find("VTKFile"), std::string::npos);
    EXPECT_NE(content.find("Collection"), std::string::npos);
}

TEST_F(IOTest, WriteVTPFile_MultipleRanks) {
    // Test writeVTPFile creates rank-specific directories
    const int rank = 2;
    const int vs_counter = 5;
    std::vector<double> masses = {5.0};
    std::vector<Position> positions = {{1.0, 2.0, 3.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}};
    std::vector<Acceleration> accelerations = {{0.01, 0.02, 0.03}};
    std::vector<std::string> names = {"Body1"};
    std::vector<int> orbit_classes = {0};
    std::vector<int> ids = {42};

    const std::string output_dir = test_dir;

    writeVTPFile(rank, vs_counter, masses, positions, velocities,
                 accelerations, names, orbit_classes,
                 ids, 5.0, -10.0, -5.0, 2.0,
                 output_dir);

    // Should create rank-specific directory
    const std::string rank_dir = output_dir + "/" + std::to_string(rank);
    EXPECT_TRUE(std::filesystem::exists(rank_dir));
    
    const std::string vtp_file = rank_dir + "/sim." + std::to_string(vs_counter) + ".vtp";
    ASSERT_TRUE(std::filesystem::exists(vtp_file));
}

// ==================== Error Handling Tests ====================

TEST_F(IOTest, ReadCSV_FileNotFound) {
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    
    EXPECT_FALSE(readCSV("nonexistent_file.csv", masses, positions, 
                         velocities, names, orbit_classes, 0));
    EXPECT_TRUE(masses.empty());
    EXPECT_TRUE(positions.empty());
}

TEST_F(IOTest, ReadCSV_EmptyFile) {
    const std::string csv_file = test_dir + "/empty.csv";
    {
        std::ofstream file(csv_file);
        // Empty file, no content
    }
    
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    
    EXPECT_FALSE(readCSV(csv_file, masses, positions, 
                         velocities, names, orbit_classes, 0));
}

TEST_F(IOTest, ReadCSV_MissingRequiredHeader) {
    const std::string csv_file = test_dir + "/bad_header.csv";
    {
        std::ofstream file(csv_file);
        file << "id,name\n";  // Missing required columns
        file << "1,Body1,5.0,1.0,2.0,3.0,0.1,0.2,0.3\n";
    }
    
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    
    EXPECT_FALSE(readCSV(csv_file, masses, positions, 
                         velocities, names, orbit_classes, 0));
}

TEST_F(IOTest, ReadCSV_MalformedLine) {
    const std::string csv_file = test_dir + "/malformed.csv";
    {
        std::ofstream file(csv_file);
        file << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        file << "1,Body1,ClassA,5.0,1.0,2.0,3.0,0.1,0.2,0.3\n";
        file << "2,Body2,ClassB,invalid,4.0,5.0,6.0,0.4,0.5,0.6\n";  // Invalid number
        file << "3,Body3,ClassC,10.0,7.0,8.0,9.0,0.7,0.8,0.9\n";
    }
    
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    
    // Should read valid lines and skip malformed ones
    EXPECT_TRUE(readCSV(csv_file, masses, positions, 
                        velocities, names, orbit_classes, 0));
    EXPECT_EQ(masses.size(), 2u);  // Only 2 valid bodies
}

TEST_F(IOTest, ReadCSV_TooFewColumns) {
    const std::string csv_file = test_dir + "/few_columns.csv";
    {
        std::ofstream file(csv_file);
        file << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        file << "1,Body1\n";  // Too few columns
    }
    
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    
    // Should skip lines with too few columns
    EXPECT_TRUE(readCSV(csv_file, masses, positions, 
                        velocities, names, orbit_classes, 0));
    EXPECT_EQ(masses.size(), 0u);
}

TEST_F(IOTest, ReadCSV_MaxBodiesLimit) {
    const std::string csv_file = test_dir + "/many_bodies.csv";
    {
        std::ofstream file(csv_file);
        file << "id,name,class,mass,pos_x,pos_y,pos_z,vel_x,vel_y,vel_z\n";
        for (int i = 0; i < 10; ++i) {
            file << i << ",Body" << i << ",ClassA,5.0,1.0,2.0,3.0,0.1,0.2,0.3\n";
        }
    }
    
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    
    // Limit to 5 bodies
    EXPECT_TRUE(readCSV(csv_file, masses, positions, 
                        velocities, names, orbit_classes, 5));
    EXPECT_EQ(masses.size(), 5u);
}

TEST_F(IOTest, SaveFinalStateCSV_ValidFile) {
    const std::string output_file = test_dir + "/final_state.csv";
    
    std::vector<double> masses = {5.0, 10.0};
    std::vector<Position> positions = {{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}, {0.4, 0.5, 0.6}};
    std::vector<std::string> names = {"Body1", "Body2"};
    
    saveFinalStateCSV(output_file, masses, positions, velocities, names);
    
    ASSERT_TRUE(std::filesystem::exists(output_file));
    
    std::ifstream file(output_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();
    
    EXPECT_NE(content.find("name,mass,x,y,z,vx,vy,vz"), std::string::npos);
    EXPECT_NE(content.find("Body1"), std::string::npos);
    EXPECT_NE(content.find("Body2"), std::string::npos);
}

TEST_F(IOTest, SaveFinalStateCSV_EmptyVectors) {
    const std::string output_file = test_dir + "/empty_final_state.csv";
    
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<std::string> names;
    
    saveFinalStateCSV(output_file, masses, positions, velocities, names);
    
    ASSERT_TRUE(std::filesystem::exists(output_file));
    
    std::ifstream file(output_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();
    
    // Should have header but no data rows
    EXPECT_NE(content.find("name,mass,x,y,z,vx,vy,vz"), std::string::npos);
}

TEST_F(IOTest, SaveState_EmptyVectors) {
    const std::string output_dir = test_dir;
    const int counter = 1;

    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;

    saveState(output_dir, counter, masses, positions, velocities);

    const std::string saved_file = output_dir + "/output_00001.csv";
    ASSERT_TRUE(std::filesystem::exists(saved_file));
    
    std::ifstream file(saved_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();
    
    EXPECT_NE(content.find("id,mass,x,y,z,vx,vy,vz"), std::string::npos);
    // Should have header but no data rows
}

TEST_F(IOTest, WriteVTPFile_EmptyVectors) {
    const int rank = 0;
    const int vs_counter = 1;
    std::vector<double> masses;
    std::vector<Position> positions;
    std::vector<Velocity> velocities;
    std::vector<Acceleration> accelerations;
    std::vector<std::string> names;
    std::vector<int> orbit_classes;
    std::vector<int> ids;

    const std::string output_dir = test_dir;

    // writeVTPFile should still emit a valid (empty) VTP for rank consistency
    writeVTPFile(rank, vs_counter, masses, positions, velocities,
                 accelerations, names, orbit_classes,
                 ids, 5.0, -10.0, -5.0, 2.0,
                 output_dir);

    // Should create file even for empty vectors
    const std::string vtp_file = output_dir + "/0/sim.1.vtp";
    ASSERT_TRUE(std::filesystem::exists(vtp_file));
    std::ifstream file(vtp_file);
    std::string content((std::istreambuf_iterator<char>(file)), {});
    file.close();
    EXPECT_NE(content.find("<VTKFile"), std::string::npos);
}

TEST_F(IOTest, WriteVTPFile_MismatchedSizes) {
    const int rank = 0;
    const int vs_counter = 1;
    std::vector<double> masses = {5.0};
    std::vector<Position> positions = {{1.0, 2.0, 3.0}};
    std::vector<Velocity> velocities = {{0.1, 0.2, 0.3}};
    std::vector<Acceleration> accelerations = {{0.01, 0.02, 0.03}};
    std::vector<std::string> names = {"Body1"};  // Only 1 name
    std::vector<int> orbit_classes = {0, 1};  // 2 classes (mismatch)
    std::vector<int> ids = {0};

    const std::string output_dir = test_dir;

    // Should handle gracefully even with mismatched sizes
    writeVTPFile(rank, vs_counter, masses, positions, velocities,
                 accelerations, names, orbit_classes,
                 ids, 5.0, -10.0, -5.0, 2.0,
                 output_dir);

    const std::string vtp_file = output_dir + "/0/sim.1.vtp";
    // Should still create file (implementation may handle mismatch)
    ASSERT_TRUE(std::filesystem::exists(vtp_file));
}
