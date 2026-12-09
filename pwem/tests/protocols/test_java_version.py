""" Reading the Java version that decides how the Java viewers are launched (no Scipion project needed). """
import unittest

from pwem.viewers.showj import parseJavaVersion


class TestJavaVersion(unittest.TestCase):

    def test_versions(self):
        self.assertEqual(parseJavaVersion('openjdk version "20-internal" 2023-03-21\nOpenJDK Runtime'), 20)
        self.assertEqual(parseJavaVersion('openjdk version "1.8.0_292"'), 1)
        self.assertEqual(parseJavaVersion('java version "17.0.2" 2022-01-18 LTS'), 17)
        self.assertEqual(parseJavaVersion('openjdk version "21" 2023-09-19'), 21)
        # Unreadable: taken as a recent Java
        self.assertEqual(parseJavaVersion('something odd'), 10)


if __name__ == "__main__":
    unittest.main()
