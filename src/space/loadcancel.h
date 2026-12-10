#ifndef LOADCANCEL_H
#define LOADCANCEL_H

// (#2249) Cancel a world load or a server join from its waiting screen. A Cancel button under the progress bar, or Esc,
// opens a small "Stop loading?" dialog: Enter or "Yes, stop" confirms; Esc again or "Keep waiting" closes it. The
// caller tears down what it was doing (the join's connection, the half-built world) and goes back to a menu.
// (#2279) A bake (Shaping the world) offers a Cancel; a cache read (Loading) does not.

enum class LoadCancelKind { Load, Join, Host };

// Once a frame, between BeginDrawing and EndDrawing, after the waiting screen is drawn: draws the button (and the dialog
// when open) and reads Esc, Enter and the mouse. True on the frame the player confirms (the dialog is then closed).
bool LoadCancel_Frame(LoadCancelKind kind);
bool LoadCancel_DialogOpen();
void LoadCancel_Reset();     // a new waiting screen: the dialog closed (queued test inputs stay)
bool LoadCancel_OffersBake(const char* what); // (#2279) true for "Shaping the world (erosion)", false otherwise

// Tests (ui/cancel-load): inputs for the coming LoadCancel_Frame calls, one a frame, as if pressed then; and how many
// times the dialog opened and a cancel was confirmed since the start.
enum class LoadCancelInput { None, Esc, Enter, ClickCancel, ClickYes, ClickKeep };
void LoadCancel_Inject(LoadCancelInput in);
void LoadCancel_Counts(int& opened, int& confirmed);
int LoadCancel_FramesShown(); // LoadCancel_Frame calls since the last Reset: the button (or dialog) has been on screen

#endif
