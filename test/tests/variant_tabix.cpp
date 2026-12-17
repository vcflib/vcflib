#include "Variant.h"

#include <htslib/bgzf.h>
#include <htslib/tbx.h>

#include <chrono>
#include <cstddef>
#include <filesystem>
#include <iostream>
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
        require(!reader.setRegion("chr1:30-40"), "Empty region should report no records");
        require(!reader.getNextVariant(variant),
                "Empty region must not return a pending whole-file record");
        require(reader.setRegion("chr1:20-20"), "Expected matching region");
        expectVariant(reader, variant, "chr1", 20);
        require(!reader.getNextVariant(variant), "Region should contain one variant");
    }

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
