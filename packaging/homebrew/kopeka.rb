class Kopeka < Formula
  desc "Fast multithreaded long-read haploid bacterial genome assembler"
  homepage "https://github.com/tseemann/kopeka"
  url "https://github.com/tseemann/kopeka/archive/refs/tags/v0.1.0.tar.gz"
  sha256 "8cb44ed9ee9023fce7276e2deea8cf964247f2129ae282fa39ed0669b60f75cc"
  license "GPL-3.0-only"

  depends_on "zlib-ng"

  def install
    system "make", "-j#{ENV.make_jobs}", "PREFIX=#{prefix}"
    system "make", "install", "PREFIX=#{prefix}"
  end

  test do
    assert_match "kopeka", shell_output("#{bin}/kopeka -V")
    assert_match "--fast", shell_output("#{bin}/kopeka -h 2>&1")
  end
end
