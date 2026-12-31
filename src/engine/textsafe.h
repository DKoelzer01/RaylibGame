#pragma once
#include <string>
#include <cstddef>
enum class TextKind { Chat, Name, Sign, Prompt, Order, Speech };
size_t TextSafe_MaxBytes(TextKind k); // Chat 256, Name 24, Sign 120, Prompt 512, Order 200, Speech 400
std::string TextSafe_Sanitize(const std::string& utf8, TextKind kind);
std::string TextSafe_EscapeMarkup(const std::string& s);
int  TextSafe_LoadWords(const std::string& fileText);
int  TextSafe_LoadWordsFile(const char* path);
void TextSafe_SetFilter(bool on);
bool TextSafe_FilterOn();
bool TextSafe_ListLoaded();
void TextSafe_PollReload();
void TextSafe_ReloadNow();
void TextSafe_SetListPathForTests(const char* path); // tests only
bool TextSafe_HasProfanity(const std::string& s);
std::string TextSafe_FilterProfanity(const std::string& s);
std::string TextSafe_PromptSlot(const std::string& label, const std::string& playerText);
std::string TextSafe_FilterModelOutput(const std::string& s);
