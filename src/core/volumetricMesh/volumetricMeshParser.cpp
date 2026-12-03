/*************************************************************************
 *                                                                       *
 * Vega FEM Simulation Library Version 4.0                               *
 *                                                                       *
 * "volumetricMesh" library , Copyright (C) 2007 CMU, 2009 MIT, 2018 USC *
 * All rights reserved.                                                  *
 *                                                                       *
 * Code author: Jernej Barbic                                            *
 * http://www.jernejbarbic.com/vega                                      *
 *                                                                       *
 * Research: Jernej Barbic, Hongyi Xu, Yijing Li,                        *
 *           Danyong Zhao, Bohan Wang,                                   *
 *           Fun Shing Sin, Daniel Schroeder,                            *
 *           Doug L. James, Jovan Popovic                                *
 *                                                                       *
 * Funding: National Science Foundation, Link Foundation,                *
 *          Singapore-MIT GAMBIT Game Lab,                               *
 *          Zumberge Research and Innovation Fund at USC,                *
 *          Sloan Foundation, Okawa Foundation,                          *
 *          USC Annenberg Foundation                                     *
 *                                                                       *
 * This library is free software; you can redistribute it and/or         *
 * modify it under the terms of the BSD-style license that is            *
 * included with this library in the file LICENSE.txt                    *
 *                                                                       *
 * This library is distributed in the hope that it will be useful,       *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of        *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the file     *
 * LICENSE.TXT for more details.                                         *
 *                                                                       *
 *************************************************************************/

#include "volumetricMeshParser.h"
#include "fileIO.h"
#include "stringHelper.h"

#include <cstring>
#include <filesystem>

namespace pgo
{
namespace VolumetricMeshes
{

VolumetricMeshParser::VolumetricMeshParser(const char *includeToken_)
{
  fin = nullptr;
  // fileStackDepth = -1;

  while (!fileStack.empty())
    fileStack.pop_back();

  if (includeToken_ == nullptr) {
    includeTokenLength = 9;
    strcpy(includeToken, "*INCLUDE ");
  }
  else {
    includeTokenLength = strlen(includeToken_);
    strcpy(includeToken, includeToken_);
  }
}

int VolumetricMeshParser::open(const char *filename)
{
  // extract directory name and filename
  // seek for last '/' in filename
  // if no '/', then directory name is "."
  // else, everything before '/' is directory name, and everything after is filename
  directoryName = BasicAlgorithms::getPathDirectoryName(filename);

  // a parser can be reopened (e.g., for the .node and .ele files)
  close();

  // now, directoryName has been extracted
  fin = fopen(filename, "r");
  if (!fin)
    return 1;

  // fileStackDepth=0;
  fileStack.push_back(fin);
  directoryStack.push_back(directoryName);

  return 0;
}

VolumetricMeshParser::~VolumetricMeshParser()
{
  close();
}

void VolumetricMeshParser::rewindToStart()
{
  if (fileStack.empty())  // no files currently opened
    return;

  while (fileStack.size() > 1) {
    fclose(fileStack[fileStack.size() - 1]);
    fileStack.pop_back();
    directoryStack.pop_back();
  }

  // now, we have fileStackDepth == 0
  fin = fileStack[0];
  rewind(fin);
}

void VolumetricMeshParser::close()
{
  while (fileStack.size() > 0) {
    fclose(fileStack[fileStack.size() - 1]);
    fileStack.pop_back();
  }
  directoryStack.clear();
  fin = nullptr;
}

void VolumetricMeshParser::beautifyLine(char *s, int numRetainedSpaces, int removeWhitespace_)
{
  if (removeWhitespace_)
    removeWhitespace(s, numRetainedSpaces);

  // upperCase(s);

  // remove trailing '\n'
  char *pos = s;
  while (*pos != '\0')
    pos++;

  if (pos != s)  // string is not zero length
  {
    for (pos--; pos != s && std::isspace(*pos); *pos = '\0')
      ;
  }
}

char *VolumetricMeshParser::getNextLine(char *s, int numRetainedSpaces, int removeWhitespace_)
{
  if (fileStack.empty())  // no file is open
    return nullptr;

  while (true) {
    if (fgets(s, 1023, fin) == nullptr) {
      if (fileStack.size() == 1)  // reached end of main file
        return nullptr;

      // end of an included file: continue after the *INCLUDE line
      fclose(fin);
      fileStack.pop_back();
      directoryStack.pop_back();
      fin = fileStack.back();
      continue;
    }

    // ignore comments and blank lines (also at the start of an included file)
    if ((s[0] == '#') || (s[0] == 13) || (s[0] == 10))
      continue;

    // handle the case where input is specified via *INCLUDE; the token is
    // matched before whitespace removal, which would join it with the filename
    char *start = s;
    while ((*start == ' ') || (*start == '\t'))
      start++;
    if (strncmp(start, includeToken, includeTokenLength) == 0) {
      openIncludeFile(start + includeTokenLength);
      continue;
    }

    beautifyLine(s, numRetainedSpaces, removeWhitespace_);

    // printf("%s\n", s);

    return s;
  }
}

void VolumetricMeshParser::openIncludeFile(const char *includeLine)
{
  // a file that includes itself would otherwise only stop when no more files can be opened
  const size_t maxIncludeDepth = 64;
  if (fileStack.size() > maxIncludeDepth) {
    printf("Error: include files are nested more than %d levels deep (is a file including itself?).\n", (int)maxIncludeDepth);
    close();
    throw -1;
  }

  std::string newFile = BasicAlgorithms::strip(includeLine);

  // relative paths are resolved next to the including file, and, for files
  // that relied on it, next to the top-level file
  std::vector<std::string> candidates;
  if (std::filesystem::path(newFile).is_absolute())
    candidates.push_back(newFile);
  else {
    candidates.push_back(directoryStack.back() + "/" + newFile);
    if (directoryStack.back() != directoryName)
      candidates.push_back(directoryName + "/" + newFile);
  }

  for (const std::string &newFileCompleteName : candidates) {
    FILE *finNew = fopen(newFileCompleteName.c_str(), "r");
    if (finNew) {
      // register the new file
      fileStack.push_back(finNew);
      directoryStack.push_back(BasicAlgorithms::getPathDirectoryName(newFileCompleteName));
      fin = finNew;
      return;
    }
  }

  printf("Error: couldn't open include file %s.\n", candidates.front().c_str());
  // exit(1);
  close();
  throw -1;
}

// convert string to uppercase
void VolumetricMeshParser::upperCase(char *s)
{
  char caseDifference = 'A' - 'a';
  for (unsigned int i = 0; i < strlen(s); i++) {
    if ((s[i] >= 'a') && (s[i] <= 'z'))
      s[i] += caseDifference;
  }
}

// erases whitespace from string s
// retains the first "numRetainedSpaces" spaces
void VolumetricMeshParser::removeWhitespace(char *s, int numRetainedSpaces)
{
  char *p = s;
  while (*p != 0) {
    while (1) {
      bool eraseCharacter = (*p == ' ');
      for (int i = 1; i <= numRetainedSpaces; i++) {
        if (*(p + i) == 0) {
          eraseCharacter = false;
          break;
        }
        eraseCharacter = (eraseCharacter && ((p == s) || (*(p + i) == ' ')));  // always erase spaces at the beginning of line
      }

      if (!eraseCharacter)
        break;

      // erase the empty space
      char *q = p;
      while (*q != 0)   // move all subsequent characters to the left
      {
        *q = *(q + 1);  // copy the next character into the current place
        q++;
      }
    }
    p++;
  }
}

}  // namespace VolumetricMeshes
}  // namespace pgo
