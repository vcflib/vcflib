#include "Variant.h"

#include <htslib/bgzf.h>
#include <htslib/tbx.h>

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>

namespace {

void require(bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void writeIndexedVcf(const std::filesystem::path& filename, int minShift) {
    std::string contents =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t10\t.\tA\tC\t.\tPASS\t.\n"
        "chr1\t20\t.\tG\tT\t.\tPASS\t.\n"
        "chr2\t5\t.\tC\tG\t.\tPASS\t.\n";
    if (minShift > 0) {
        contents += "chr2\t600000000\t.\tA\tG\t.\tPASS\t.\n";
    }

    BGZF* output = bgzf_open(filename.string().c_str(), "w");
    require(output != nullptr, "Could not create BGZF VCF");
    const auto bytesWritten = bgzf_write(output, contents.data(), contents.size());
    const int closeResult = bgzf_close(output);
    require(bytesWritten >= 0 && static_cast<std::size_t>(bytesWritten) == contents.size(),
            "Could not write complete BGZF VCF");
    require(closeResult == 0, "Could not close BGZF VCF");
    require(tbx_index_build(filename.string().c_str(), minShift, &tbx_conf_vcf) == 0,
            "Could not build tabix index");
}

void expectVariant(vcflib::VariantCallFile& reader, vcflib::Variant& variant,
                   const std::string& chromosome, long position) {
    require(reader.getNextVariant(variant), "Expected a variant");
    require(variant.sequenceName == chromosome, "Unexpected chromosome");
    require(variant.position == position, "Unexpected position");
}

void testIndexType(const std::filesystem::path& directory, int minShift,
                   const std::string& suffix) {
    const auto filename = directory / ("variants-" + suffix + ".vcf.gz");
    writeIndexedVcf(filename, minShift);

    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open indexed VCF");
        vcflib::Variant variant(reader);
        const auto header = reader.getHeaderLinesFromFile();
        require(header.size() >= 2 && header[0] == "##fileformat=VCFv4.2",
                "Indexed header must remain available after opening");
        expectVariant(reader, variant, "chr1", 10);
        expectVariant(reader, variant, "chr1", 20);
        expectVariant(reader, variant, "chr2", 5);
        if (minShift > 0) {
            expectVariant(reader, variant, "chr2", 600000000);
        }
        require(!reader.getNextVariant(variant), "Sequential iteration should be exhausted");
    }

    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open indexed VCF");
        vcflib::Variant variant(reader);
        require(reader.setRegion("chr1:20-20"), "Expected matching region");
        require(reader.open(filename.string()), "Reopening indexed VCF failed");
        expectVariant(reader, variant, "chr1", 10);
        try {
            reader.open((directory / "missing.vcf.gz").string());
            throw std::runtime_error("Opening a missing file should fail");
        } catch (const std::runtime_error& error) {
            require(std::string(error.what()).find("Failed to open indexed VCF") != std::string::npos,
                    "Unexpected error when opening missing file");
        }
        require(!reader.is_open(), "Failed reopening must leave the reader closed");
        require(reader.file_pos() == -1, "Closed reader must not expose an old file position");
        require(!reader.getNextVariant(variant), "Closed reader must not return a stale record");
        const auto unindexed = directory / ("unindexed-" + suffix + ".vcf.gz");
        std::filesystem::copy_file(filename, unindexed);
        bool indexFailed = false;
        try {
            reader.open(unindexed.string());
        } catch (const std::runtime_error&) {
            indexFailed = true;
        }
        require(indexFailed && !reader.is_open(), "Missing index must leave the reader closed");
        require(reader.open(filename.string()), "Reader did not recover after failed reopen");
        expectVariant(reader, variant, "chr1", 10);
        std::istringstream plain(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr3\t7\t.\tA\tG\t.\tPASS\t.\n");
        require(reader.open(plain), "Reopening as a stream failed");
        expectVariant(reader, variant, "chr3", 7);
        require(reader.open(filename.string()), "Reopening from stream failed");
        expectVariant(reader, variant, "chr1", 10);
    }

    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open indexed VCF");
        vcflib::Variant variant(reader);
        require(!reader.setRegion("chr1:30-40"), "Empty region should report no records");
        require(!reader.getNextVariant(variant),
                "Empty region must not return a pending whole-file record");
        require(reader.setRegion("chr1:20-20"), "Expected matching region");
        expectVariant(reader, variant, "chr1", 20);
        require(!reader.getNextVariant(variant), "Region should contain one variant");
    }
}

void testReadErrorsAndOffsets(const std::filesystem::path& directory, int minShift,
                              const std::string& suffix) {
    const auto filename = directory / ("large-" + suffix + ".vcf.gz");
    const std::string header =
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    BGZF* output = bgzf_open(filename.string().c_str(), "w");
    require(output != nullptr, "Could not create large indexed VCF");
    std::string contents = header;
    for (int i = 1; i <= 20000; ++i) {
        contents += "chr1\t" + std::to_string(i) + "\t.\tA\tC\t.\tPASS\t.\n";
    }
    const auto bytesWritten = bgzf_write(output, contents.data(), contents.size());
    const int closeResult = bgzf_close(output);
    require(bytesWritten >= 0 && static_cast<std::size_t>(bytesWritten) == contents.size()
            && closeResult == 0, "Could not write large indexed VCF");
    require(tbx_index_build(filename.string().c_str(), minShift, &tbx_conf_vcf) == 0,
            "Could not index large VCF");
    const auto size = std::filesystem::file_size(filename);
    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open large VCF");
        vcflib::Variant variant(reader);
        for (int i = 1; i <= 1000; ++i) {
            expectVariant(reader, variant, "chr1", i);
        }
        const auto earlierPos = reader.file_pos();
        require(earlierPos >= 0 && static_cast<std::uintmax_t>(earlierPos) <= size,
                "Early file position must be a physical compressed-file offset");
        for (int i = 1001; i <= 15000; ++i) {
            expectVariant(reader, variant, "chr1", i);
        }
        const auto position = reader.file_pos();
        require(position >= 0 && static_cast<std::uintmax_t>(position) <= size,
                "File position must be a physical compressed-file offset");
        require(position > earlierPos,
                "File position must advance across BGZF blocks");
    }

    std::filesystem::resize_file(filename, size * 3 / 4);
    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open truncated VCF");
        vcflib::Variant variant(reader);
        bool failed = false;
        try {
            while (reader.getNextVariant(variant)) {}
        } catch (const std::runtime_error&) {
            failed = true;
        }
        require(failed, "Truncated sequential input must report a read error");
    }
    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open truncated VCF");
        bool failed = false;
        try {
            reader.setRegion("chr1:10000-20000");
            vcflib::Variant variant(reader);
            while (reader.getNextVariant(variant)) {}
        } catch (const std::runtime_error&) {
            failed = true;
        }
        require(failed, "Truncated region input must report a read error");
    }
}

void testRepeatedRegions(const std::filesystem::path& directory, int minShift,
                         const std::string& suffix) {
    const auto filename = directory / ("variants-" + suffix + ".vcf.gz");
    {
        vcflib::VariantCallFile reader;
        require(reader.open(filename.string()), "Could not open indexed VCF");
        vcflib::Variant variant(reader);
        require(reader.setRegion("chr1:10-10"), "Expected first region to match");
        require(!reader.setRegion("chr1:30-40"), "Empty region should report no records");
        require(!reader.getNextVariant(variant),
                "Failed re-query must not return a stale prefetched record");
        require(reader.setRegion("chr2:5-5"), "Expected re-query to recover");
        expectVariant(reader, variant, "chr2", 5);
        require(!reader.getNextVariant(variant), "Region should contain one variant");
        require(!reader.setRegion("missing:1-1"), "Unknown contig should report no records");
        require(!reader.getNextVariant(variant), "Unknown contig must not return a record");
        if (minShift > 0) {
            require(reader.setRegion("chr2:600000000-600000000"),
                    "CSI should support positions beyond the TBI limit");
            expectVariant(reader, variant, "chr2", 600000000);
            require(!reader.getNextVariant(variant), "Region should contain one variant");
        }
    }
}

void testEmptyVcf(const std::filesystem::path& directory, int minShift,
                  const std::string& suffix) {
    const auto filename = directory / ("empty-" + suffix + ".vcf.gz");
    const std::string contents =
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    BGZF* output = bgzf_open(filename.string().c_str(), "w");
    require(output != nullptr, "Could not create empty BGZF VCF");
    const auto bytesWritten = bgzf_write(output, contents.data(), contents.size());
    const int closeResult = bgzf_close(output);
    require(bytesWritten >= 0 && static_cast<std::size_t>(bytesWritten) == contents.size()
            && closeResult == 0, "Could not write empty BGZF VCF");
    require(tbx_index_build(filename.string().c_str(), minShift, &tbx_conf_vcf) == 0,
            "Could not index empty BGZF VCF");

    vcflib::VariantCallFile reader;
    require(reader.open(filename.string()), "Could not open header-only indexed VCF");
    const auto header = reader.getHeaderLinesFromFile();
    require(header.size() >= 2 && header[0] == "##fileformat=VCFv4.2",
            "Header-only indexed VCF must expose its header lines");
    vcflib::Variant variant(reader);
    require(!reader.getNextVariant(variant),
            "Header-only indexed VCF must yield no variants");
    require(!reader.setRegion("chr1:1-10"),
            "Region query on header-only indexed VCF should return false");
    require(!reader.getNextVariant(variant),
            "Header-only indexed VCF must remain exhausted after empty region query");
}

void testOlderIndex(const std::filesystem::path& directory, int minShift,
                    const std::string& suffix) {
    const auto filename = directory / ("variants-" + suffix + ".vcf.gz");
    const auto index = filename.string() + (minShift ? ".csi" : ".tbi");
    std::filesystem::last_write_time(
        index, std::filesystem::last_write_time(filename) - std::chrono::hours(1));
    vcflib::VariantCallFile reader;
    require(reader.open(filename.string()), "Could not open VCF with older index");
    vcflib::Variant variant(reader);
    require(reader.setRegion("chr1:20-20"), "Older valid index should remain usable");
    expectVariant(reader, variant, "chr1", 20);
}

} // namespace

int main() {
    try {
        const auto timestamp = std::chrono::steady_clock::now().time_since_epoch().count();
        const auto directory = std::filesystem::temp_directory_path() /
            ("vcflib-tabix-test-" + std::to_string(timestamp));
        require(std::filesystem::create_directory(directory),
                "Could not create test directory");

        try {
            testIndexType(directory, 0, "tbi");
            testIndexType(directory, 14, "csi");
            testRepeatedRegions(directory, 0, "tbi");
            testRepeatedRegions(directory, 14, "csi");
            testOlderIndex(directory, 0, "tbi");
            testOlderIndex(directory, 14, "csi");
            testEmptyVcf(directory, 0, "tbi");
            testEmptyVcf(directory, 14, "csi");
            testReadErrorsAndOffsets(directory, 0, "tbi");
            testReadErrorsAndOffsets(directory, 14, "csi");
        } catch (...) {
            std::error_code error;
            std::filesystem::remove_all(directory, error);
            throw;
        }

        std::error_code error;
        std::filesystem::remove_all(directory, error);
        require(!error, "Could not remove test directory");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
